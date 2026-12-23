"""WFI19: WFI10's joint fit with the five lanes' numbers put in. python3 -W ignore -B wfi19.py null | plant | real <inputs.json>  (WFI10_STORE, WFI7_STORE, WFI7_CAT: outside git)
inputs: noise [middle, low, high] dex; light {f: 3 factors, own: 3 errors, common: 1 error} (fractions); sim [{name, light: 3, speed: 3, number: 3, scatter: bool}] one-sigma effects in ln
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, json, time; H19 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(H19), "WFI13_noisy_star_masses"))
from wfi13 import *
NAMES = ("light", "speed", "number"); NONE = dict(noise=[0., 0., 0.], light=dict(f=[1., 1., 1.], own=[0., 0., 0.], common=0.), sim=[])
class J19(Joint):
    """the same residuals, with one covariance over all nine so that a freedom of the simulation moves light, speeds and numbers together"""
    def __init__(s, l, v, inp, slip=1.):
        a = np.array(l["a"]) * np.array(inp["light"]["f"]) * slip; own = np.hypot(np.array(l["s"]) * np.array(inp["light"]["f"]) * slip, a * np.array(inp["light"]["own"])); super().__init__(dict(l, a=a, s=own), v)
        C = np.zeros((9, 9))
        for i, k in enumerate(NAMES): C[3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.linalg.inv(s.C[k])
        u = np.r_[a * inp["light"]["common"], np.zeros(6)]; C += np.outer(u, u)
        for x in inp["sim"]: u = np.r_[a * np.array(x["light"], float), np.array(x["speed"], float), np.array(x["number"], float)]; C += np.outer(u, u)
        s.I = np.linalg.inv(C)
    def chi(s, D, q, m=1., parts=False):
        r = s.res(D, q, m); w = np.concatenate([r[k] for k in NAMES]); return dict(zip(NAMES, (float((w * (s.I @ w))[3 * i:3 * i + 3].sum()) for i in range(3)))) if parts else float(w @ s.I @ w)
def at_noise(x, n): return float(np.interp(n, NS, x))
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = sys.argv[1]; OUT = []; T0 = time.time()
    def P_(s): print(s, flush=True); OUT.append(s)
    SM_ = {s: Sim(*([f"2720_{s}"] if s else [])) for s in NS}; L = {k: {s: light(Sky(k), SM_[s]) for s in NS} for k in ("kids", "new")}; V = {(nm, s): sp(nm, bx(nm, s)) for nm in ("desi", "fresh") for s in NS}; PAIRS = [(k, nm) for k in ("kids", "new") for nm in ("desi", "fresh")]
    def fit(inp, k, nm, n):
        """chi-square at noise n: straight line between the two boxes that hold it"""
        ss = [s for i, s in enumerate(NS) if (i + 1 < len(NS) and NS[i + 1] > n and s <= n + 1e-9) or (s >= n - 1e-9 and (i == 0 or NS[i - 1] < n - 1e-9))]; g = {}
        for s in sorted(set(ss)): J = J19(L[k][s], V[nm, s], inp); g[s] = J.best()
        t = sorted(g); return float(np.interp(n, t, [g[s][0] for s in t])), g[min(t, key=lambda s: abs(s - n))]
    if mode == "null":
        for k, nm in PAIRS: X = [J19(L[k][s], V[nm, s], NONE).best()[0] for s in NS]; Y = [Joint(L[k][s], V[nm, s]).best()[0] for s in NS]; P_(f"{'PASS' if np.abs(np.subtract(X, Y)).max() < .05 else 'FAIL'} nothing put in, light {k}, sky {nm}: chi-square by noise {f(X, 1)} | WFI13's own fit {f(Y, 1)}")
    else:
        inp = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else NONE; n = inp["noise"][0]; R = {}
        def row(name, i_, nn): R[name] = [fit(i_, k, nm, nn)[0] for k, nm in PAIRS]; P_(f"{name}: chi-square for 5 (KiDS DESI, KiDS fresh, DECADE DESI, DECADE fresh) {f(R[name], 1)}; chances " + " ".join(f"{chi2.sf(x, 5):.2g}" for x in R[name])); return R[name]
        base = row("nothing put in", NONE, 0.); full = row("all put in, middle values", inp, n); row("star-mass error at its low end", inp, inp["noise"][1]); row("star-mass error at its high end", inp, inp["noise"][2]); row("without star-mass error", inp, 0.); row("without the light's correction", dict(inp, light=NONE["light"]), n); row("without the simulation's freedoms", dict(inp, sim=[]), n)
        for x in inp["sim"]: row(f"   without '{x['name']}'", dict(inp, sim=[y for y in inp["sim"] if y is not x]), n)
        # does the widened fit still notice light at 0.70 of what the halo gives? the sky is made from the fit's own best halo
        see = []
        for k, nm in PAIRS:
            s = min(NS, key=lambda x: abs(x - n)); J = J19(L[k][s], V[nm, s], inp); b = J.best(); g = J.at(J.l["G"], b[1], J.l); r = J.res(b[1], b[2]); v = dict(V[nm, s], P=V[nm, s]["P"] - r["speed"], M=V[nm, s]["M"] - r["number"]); fl = np.array(inp["light"]["f"]); see.append(math.sqrt(max(J19(dict(L[k][s], a=.7 * g / fl), v, inp).best()[0], 0)))
        P_("a planted light deficit of 0.70 is noticed at (errors) " + f(see, 1)); p = [chi2.sf(x, 5) for x in full]; half = all(max(x - 5, 0) <= .5 * (y - 5) for x, y in zip(full, base)); fits = min(p) >= .05; w16 = inp.get("wfi16", ""); ok16 = not any(t in w16 for t in ("SEES LESS", "SEES MORE")); P_(f"WFI16 says: {w16 or 'not given'}"); P_("WORD: " + ("RESOLVED BY ORDINARY CAUSES" if fits and ok16 and min(see) >= 2 else "ALLOWED BY ORDINARY CAUSES, NOT PROVEN" if fits and ok16 else "PARTLY EXPLAINED" if min(p) >= .01 or half else "NOT RESOLVED"))
    print(f"{time.time() - T0:.0f} s"); open(os.path.join(H19, f"wfi19_{mode}.out"), "w").write("\n".join(OUT) + "\n")
