#!/usr/bin/env python3
"""LDR2 known answers and twins. No real speed of the fresh sky. python3 -W ignore -B ldr2_controls.py mock <class> <q> <seed> | desi <foot> | shift | twins -> tmp/*.json"""
from ldr2_core import *; import ldr1_controls as K; from collections import Counter
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "mock":
        n, q0, sd = sys.argv[2], float(sys.argv[3]), int(sys.argv[4]); S = sky("fresh"); S["dv"] = np.zeros(len(S["dv"])); LH = lnH(S, "canonical"); T = dict(S, lm=S["lm"] + LH[0] / LN10); sel = S["has"] & (S["lm"] >= 10.9) & (S["lm"] < 11.8) & classes(S)[n]; rng = np.random.default_rng(sd); r = []
        for m in range(25): o = need(T, sel, seed=m, nb=40, full=False, dv=K.plant(T, sel, q0, rng)); l = np.log(o["N"][:, 0]); r.append([l[0] - np.log(q0), l[1:].std()])
        json.dump(r, open(os.path.join(T2, f"mock_{n}_{q0}_{sd}.json"), "w")); print("mock", n, q0, sd, "done", flush=True)
    if a == "desi":
        S = sky("desi"); f = sys.argv[2]; LH = lnH(S, f); ref = dict(slow=None); o = {}
        for n, x in classes(S).items(): o[n] = float(np.exp(q_of(S, S["has"] & x, LH, f, nb=2)[0][0]))
        sg = S["sg"]; o["bins"] = [float(np.exp(q_of(S, S["has"] & (sg >= p) & (sg < q), LH, f, nb=2)[0][0])) for p, q in zip(SB[:-1], SB[1:])]; L = json.load(open(os.path.join(HL, "tmp", f"flip_{f}.json"))); t = [L[k]["q"] for k in L if k.startswith("speed")]; d = np.log(np.array(o["bins"]) / t); json.dump(dict(o, dev=d.tolist()), open(os.path.join(T2, f"desi_{f}.json"), "w")); print(f"KA-b [{f}] LDR1's sample through this code: q slow / middle / fast {o['slow']:.2f} / {o['middle']:.2f} / {o['fast']:.2f}; seven bins against LDR1's, ln, largest difference {np.abs(d).max():.3f}: {'PASS' if np.abs(d).max() < .10 else 'FAIL'}", flush=True)
    if a == "shift":
        S = sky("fresh_shift"); T = dict(S, lm=S["lm"] + lnH(S, "canonical")[0] / LN10); ok = []
        for n, x in classes(S).items():
            k = (S["has"] & S["ok"] & x)[S["i"]] & (S["R"] < 300); i = S["i"][k]; V = Vh(T["lm"][i], "canonical"); H = np.unique(i); pos = np.searchsorted(H, i); nh = np.bincount(pos); rng = np.random.default_rng(1); M = np.array([np.ones(len(H))] + [np.bincount(rng.integers(0, len(H), len(H)), minlength=len(H)) for _ in range(200)]); w = M[:, pos] / nh[pos]; g = ratios(S["dv"][k] / V, V, 2000., np.array([1.]))[:, 0] - 1; e = (w @ g) / (w @ (g * g)); ok.append(abs(e[0]) < 3 * e[1:].std()); print(f"KA-c hosts moved by 6000 km/s, {n}: pairs {k.sum():,}, share of a companion-like Gaussian {e[0]:+.3f} +- {e[1:].std():.3f}: {'PASS' if ok[-1] else 'FAIL'}", flush=True)
    if a == "twins":
        import glob; E = {}
        for n in CL:
            for q0 in (1.0, 3.0):
                r = np.array([x for f in glob.glob(os.path.join(T2, f"mock_{n}_{q0}_*.json")) for x in json.load(open(f))])
                if len(r): b = float(np.exp(r[:, 0].mean())); E[f"{n}|{q0}"] = dict(back=b, scatter=float(r[:, 0].std()), quoted=float(r[:, 1].mean()), n=len(r), cover=float(np.mean(np.abs(r[:, 0]) < r[:, 1]))); print(f"KA-a {n}, planted q {q0}: {len(r)} mocks, back {b:.3f} of it +- {r[:, 0].std() / len(r) ** .5:.3f}, quoted {r[:, 1].mean():.3f}, scatter {r[:, 0].std():.3f}, covers {E[f'{n}|{q0}']['cover']:.2f}: {'PASS' if abs(b - 1) < .07 else 'FAIL'}")
        inf = [max([1.] + [v["scatter"] / v["quoted"] for k, v in E.items() if k.startswith(n)]) for n in CL]; sg = [max(v["scatter"] for k, v in E.items() if k.startswith(n)) for n in CL]; json.dump(dict(E=E, infl=inf, sig=sg), open(os.path.join(T2, "ka.json"), "w")); print("error factors", np.round(inf, 2).tolist()); rng = np.random.default_rng(4)
        for nm, tr in (("LDR1's table", (.80, 2.75)), ("one q of 1.3", (1.3, 1.3))):
            c = Counter()
            for _ in range(500): x = [np.log(t) + s * rng.standard_normal() for t, s in zip(tr, (sg[0], sg[2]))]; d = [v + s * np.r_[0, rng.standard_normal(200)] for v, s in zip(x, (sg[0], sg[2]))]; y = np.log(tr[1] / tr[0]) + 1.15 * np.hypot(sg[0], sg[2]) * rng.standard_normal(); c[word(dict(slow=dict(q=d[0]), fast=dict(q=d[1]), C=y + 1.15 * np.hypot(sg[0], sg[2]) * np.r_[0, rng.standard_normal(200)]))[0]] += 1
            print(f"twin, truth {nm}: " + ", ".join(f"{k} {v / 5:.0f} %" for k, v in c.most_common()), flush=True)
