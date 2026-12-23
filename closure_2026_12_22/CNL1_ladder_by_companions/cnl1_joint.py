#!/usr/bin/env python3
"""CNL1 after the words, NOT frozen: where would form B's joint have to sit? Below a switch speed V_s a rung has form B's halo (the law inside the third caustic), above it the reference layout, both on the ordinary matter the rung holds. No free number but V_s. Bias of the method: the planted law's ratio, for both layouts. python3 -W ignore -B cnl1_joint.py -> cnl1_joint.out, cnl1_joint.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_read import *; O = []
def P(s=""): print(s, flush=True); O.append(s)
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); c = cat(); D = {}; J = json.load(open(os.path.join(XC, "sky.json")))
    for arm in ("fresh", "cat"):
        S = real(arm, c)
        for kd in ("form", "ref"): KIND[0] = kd; D[arm, kd] = lads(S, nb=20)
    KIND[0] = "law"; out = {}
    for foot in FT:
        for arm in ("fresh", "cat"):
            T = []
            for i in CL:
                L = {k: v for k, v in J[arm][str(i)].items()}; g = grade(L, foot, i, world(i, arm, foot), world(i, arm, "halos"), GC[str(i)])
                for a, n in enumerate(g["n"]): V = (6.674e-11 * g["H"][a] * 10 ** L[n]["lm"] * 1.98847e30 * A0[foot]) ** .25 / 1e3; e = math.sqrt(g["e"][a] ** 2 + g["eH"][a] ** 2 + .1 ** 2); T.append((V, i, n, D[arm, "form"][i][n]["q"][foot] - g["pr"][a] - math.log(g["H"][a]), D[arm, "ref"][i][n]["q"][foot] - g["pr"][a] - math.log(g["H"][a]), e, g["q"][a] - g["pr"][a] - math.log(g["H"][a])))
            T.sort(); v = np.array([t[0] for t in T]); f, r, e = (np.array([t[k] for t in T]) for k in (3, 4, 5)); X = [float((np.where(v < s, f, r) ** 2 / e ** 2).sum()) for s in np.r_[0, v + .01]]; b = int(np.argmin(X)); s = np.r_[0, v + .01]; ok = [round(float(x)) for x, y in zip(s, X) if y < X[b] + 4]; m2 = [t for t in T if t[1] == 2]; ch = lambda k: sum((t[k] / t[5]) ** 2 for t in m2)
            P(f"\n[{foot}] {arm}: chi-square of {len(T)} rungs, form B's halo everywhere (rule 6 as it stands) {X[-1]:.1f}; reference layout everywhere {X[0]:.1f}; best with a switch at {s[b]:.0f} km/s {X[b]:.1f}; switch speeds within 4 of the best: {ok}; class 2 alone: rule 6 {ch(3):.1f}, reference {ch(4):.1f}, law without edge {ch(6):.1f}, for {len(m2)}")
            for t in T: P(f"   law's speed on what it holds {t[0]:.0f} km/s, class {t[1]}, {t[2]} companions: need over held, form B {np.exp(t[3]):.2f}, reference layout {np.exp(t[4]):.2f} (+- {t[5]:.2f} in ln)")
            out[f"{foot} {arm}"] = dict(rule6=X[-1], ref=X[0], best=X[b], vs=float(s[b]), ok=ok, table=T)
    json.dump(out, open(os.path.join(HC, "cnl1_joint.json"), "w"), indent=1); open(os.path.join(HC, "cnl1_joint.out"), "w").write("\n".join(O) + "\n")
