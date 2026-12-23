"""WFI19, the combined fit (criteria, A1, A2): WFI14's boxes, WFI17's factors on light, WFI15's ranges. python3 -W ignore -B wfi19_sum.py null | real  (WFI10_STORE, WFI7_STORE, WFI7_CAT, WFI14_STORE: outside git)
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, json, time; H19 = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H19); sys.path[:0] = [os.path.join(UP, "WFI14_star_mass_errors"), H19]; sys.dont_write_bytecode = True
from wfi14_fit import *; from wfi19 import J19, NONE, NAMES
RG = json.load(open(os.path.join(UP, "WFI15_is_it_the_simulation", "wfi15_ranges.json"))); Z3 = np.zeros(3)
C17 = {"frozen": dict(f=[1.14, 1.04, .97], own=[0., 0., 0.], common=.155), "post hoc": dict(f=[1.26, 1.14, 1.02], own=[0., 0., 0.], common=.15), "one": dict(f=[1., 1., 1.], own=[0., 0., 0.], common=.03), "none": NONE["light"]}      # WFI17: 0.17 0.16 0.15 over 1.14 1.04 0.97 is 0.149 0.154 0.155
F16 = lambda q: float(np.interp(q, (0, .25, .5, .75, 1.), (.95, .83, .76, .71, .67))); PAIRS = [(k, nm) for k in ("kids", "new") for nm in ("desi", "fresh")]; SKY = {k: Sky(k) for k in ("kids", "new")}; CA = {}
def lt(tag, k):
    if (tag, k) not in CA: CA[tag, k] = light(SKY[k], CA.setdefault(("s", tag), sim(tag)))
    return CA[tag, k]
def sv(tag, nm):
    if ("v", tag, nm) not in CA: CA["v", tag, nm] = sp(nm, bt(tag, nm))
    return CA["v", tag, nm]
def joint(k, nm, br, c17="frozen", move=True, ranges=True, conc=False, gas0=False, plant=None):
    """one pairing on the box with star-mass error br (None, LOW, MID, HIGH)"""
    l = lt(br, k); v = sv(None if br is None else br if nm == "desi" else "F" + br, nm); mid = {q: Z3 + (sum(np.array(x[q]) for x in RG[nm]["middle"]) if move and not gas0 else 0.) for q in NAMES}
    use = [x for x in RG[nm]["one_error"] if not x["scatter"] and not x["name"].startswith("orphans") and (conc or not x["name"].startswith("concentrations"))] if ranges else []
    if gas0: use = [dict(x, **{q: list(np.array(x[q]) * .61 / .35) for q in NAMES}) if x["name"].startswith("gas") else x for x in use]
    l = dict(l, a=l["a"] * np.exp(-mid["light"]), s=l["s"] * np.exp(-mid["light"])); v = dict(v, P=v["P"] - mid["speed"], M=v["M"] - mid["number"]); inp = dict(light=C17[c17], sim=use)
    if plant is None: return J19(l, v, inp)
    J, b = plant; g = J.at(J.l["G"], b[1], J.l); r = J.res(b[1], b[2]); return J19(dict(l, a=.7 * g / np.array(C17[c17]["f"])), dict(v, P=v["P"] - r["speed"], M=v["M"] - r["number"]), inp)
def row(P_, name, brs, kw):
    """chi-square per pairing (mean over the boxes brs), the word and what it rests on"""
    X, FL, SE, QS = [], [], [], []
    for k, nm in PAIRS:
        c, s, qs = [], [], []
        for br in brs: J = joint(k, nm, br, **kw); b = J.best(); c.append(b[0]); qs.append(b[2]); s.append(joint(k, nm, br, plant=(J, b), **kw).best()[0])
        X.append(np.mean(c)); QS.append(np.mean(qs)); SE.append(np.sqrt(max(np.mean(s), 0)))
    c17 = C17[kw.get("c17", "frozen")]; m = 1.05 if kw.get("c17", "frozen") == "frozen" else float(np.mean(c17["f"])); F = [F16(q) * m for q in QS]; eF = [np.hypot(.10, c17["common"] * x) for x in F]; nF = [(1 - x) / e for x, e in zip(F, eF)]; p = [chi2.sf(x, 5) for x in X]; half = all(max(x - 5, 0) <= .5 * (y - 5) for x, y in zip(X, BASE)); fits = min(p) >= .05 and max(np.abs(nF)) < 2
    w = "RESOLVED BY ORDINARY CAUSES" if fits and min(SE) >= 2 else "ALLOWED BY ORDINARY CAUSES, NOT PROVEN" if fits else "PARTLY EXPLAINED" if min(p) >= .01 or half else "NOT RESOLVED"
    P_(f"{name}: chi-square for 5 {f(X, 1)} (chances {' '.join(f'{x:.2g}' for x in p)}); orphans kept {f(QS)}; light over motion {f(F)}, errors from 1 {f(nF, 1)} (with 0.10 alone {f([(1 - x) / .10 for x in F], 1)}); 0.70 planted seen at {f(SE, 1)}: {w}"); return w, np.array(X)
BASE = np.array([28.9, 21.6, 29.8, 24.4])
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = sys.argv[1]; OUT = []; T0 = time.time()
    def P_(s): print(s, flush=True); OUT.append(s)
    P_("order of the four numbers: KiDS with DESI, KiDS with the fresh sky, DECADE with DESI, DECADE with the fresh sky")
    nil = dict(c17="none", move=False, ranges=False)
    if mode == "null":
        w, X = row(P_, "nothing put in", (None,), nil); P_(f"{'PASS' if np.abs(X - BASE).max() < .1 else 'FAIL'} WFI10's four chi-squares come back"); w, X = row(P_, "WFI14's low error alone", ("LOW",), nil); P_(f"{'PASS' if np.abs(X - np.array([20.4, 15.6, 20.2, 17.3])).max() < .1 else 'FAIL'} WFI14's own four come back")
    else:
        R = {}; M = ("LOW", "HIGH")
        for n, brs, kw in (("nothing put in", (None,), nil), ("MAIN, star-mass error half way", M, {}), ("star-mass error at its low end (DESI's own)", ("LOW",), {}), ("star-mass error at its high end (with a generous shared part)", ("HIGH",), {}), ("star-mass error, WFI14's own middle box", ("MID",), {}), ("WFI14 left out", (None,), {}), ("WFI15 left out", M, dict(move=False, ranges=False)), ("WFI17 left out", M, dict(c17="none")), ("WFI17 at 1 +- 0.03", M, dict(c17="one")), ("WFI17's post hoc line", M, dict(c17="post hoc")), ("concentrations put in too", M, dict(conc=True)), ("box not moved by the gas, wider error about zero", M, dict(gas0=True)), ("only WFI14", M, nil), ("only WFI15", (None,), dict(c17="none")), ("only WFI17", (None,), dict(move=False, ranges=False))): R[n] = row(P_, n, brs, kw)
        main = R["MAIN, star-mass error half way"]; vote = ["star-mass error at its low end (DESI's own)", "star-mass error, WFI14's own middle box", "WFI14 left out", "WFI15 left out", "WFI17 left out"]; ch = [n for n in vote if R[n][0] != main[0]]; P_(f"WORD: {main[0]}{' [FRAGILE: ' + '; '.join(ch) + ']' if ch else ', no voting row changes it'}")
        up = {n: R[n + " left out"][1] - main[1] for n in ("WFI14", "WFI15", "WFI17")}; P_("chi-square gained by each lane (rise when it is left out): " + "; ".join(f"{n} {f(x, 1)}" for n, x in up.items())); top = [n for n in up if sum((up[n] >= 4) & (up[n] > np.max([up[o] for o in up if o != n], 0))) >= 3]; P_("largest cause by the rule: " + (top[0] if top else "no single one"))
        P_("second fit, a slip near galaxies put in on top (light over matter free, 4 degrees):")
        for br in ("LOW", "HIGH"):
            o = []
            for k, nm in PAIRS: J = joint(k, nm, br); a, b = J.best(), J.best(True); o.append(f"{b[3]:.2f} (chi-square {a[0]:.1f} to {b[0]:.1f})")
            P_(f"   {br}: " + "; ".join(o))
        for k, nm in PAIRS: J = joint(k, nm, "LOW"); b = J.best(); r = J.res(b[1], b[2]); P_(f"   what is left, LOW, {k} with {nm}: light {f(r['light'])} speed {f(r['speed'])} numbers {f(r['number'])}; halo shift {f(b[1])}; orphans kept {b[2]:.2f}")
    print(f"{time.time() - T0:.0f} s"); open(os.path.join(H19, f"wfi19_sum_{mode}.out"), "w").write("\n".join(OUT) + "\n")
