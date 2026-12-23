#!/usr/bin/env python3
"""CNL1 reading of the sky (FROZEN_CRITERIA.md 2821a6f6d4). speeds: both arms, both classes, need per rung; writes the gas temperatures the X-ray step uses. words: with the gas measured. rows: every row of the criteria. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_grade import *; O = []
def P(s=""): print(s, flush=True); O.append(s)
f2 = lambda q, e, a=2: f"{np.exp(q):.1f} [{np.exp(q - a * e):.1f}, {np.exp(q + a * e):.1f}]"
def lads(S, nb=60, **k): return {i: ladder(cls(S, i), foot=FT, nb=nb, **k) for i in CL}
if __name__ == "__main__":
    what = sys.argv[1]; J = os.path.join(XC, "sky.json")
    if what == "speeds":
        P(__doc__.split("speeds:")[0]); c = cat(); out = {}
        for arm in ("fresh", "cat"):
            L = lads(real(arm, c)); out[arm] = L
            for i in CL:
                h = world(i, arm, "halos"); P(f"\n{arm} arm, class {i} (log star mass {EB[i]} to {EB[i + 1]})")
                for n, r in L[i].items(): P(f"  {n} companions: {r['hosts']:,} hosts, {r['pairs']:,} pairs, floor {r['share']:.2f}, width {r['kms']:.0f} +- {r['ekms']:.0f} km/s (ordinary halos {h[n]['kms']:.0f}); need {f2(r['q']['canonical'], r['eq'])} / {f2(r['q']['alt'], r['eq'])} host star masses (ordinary halos {np.exp(h[n]['q']['canonical']):.1f} / {np.exp(h[n]['q']['alt']):.1f}); companions' stars {r['sN']:.2f}")
        json.dump(out, open(J, "w")); K = {}
        for i in CL: K[str(i)] = [float(.6 * 1.6726e-27 * (np.average([out[a][i][n]["kms"] for a in out if n in out[a][i]], weights=[out[a][i][n]["pairs"] for a in out if n in out[a][i]]) * 1e3) ** 2 / 1.602e-16) if any(n in out[a][i] for a in out) else 1. for n in CN]
        json.dump(K, open(os.path.join(HC, "cnl1_kt.json"), "w")); P(f"\ngas temperature per rung, keV: class 2 {np.round(K['2'], 2).tolist()}, class 1 {np.round(K['1'], 2).tolist()}")
    if what == "words":
        P(__doc__.split("speeds:")[0]); D = json.load(open(J)); D = {a: {int(i): x for i, x in y.items()} for a, y in D.items()}; W = {}
        for foot in FT:
            for arm in ("fresh", "cat"):
                r = W[f"{foot} {arm}"] = allwords(D[arm], arm, foot, GC); P(f"\n[{foot}] {arm} arm\n  WORD 1: {r['w1']}\n  WORD 2: {r['w2']} (chi-square law {r['g'][2]['law']:.1f}, ordinary halos {r['g'][2]['hal']:.1f}, for {r['g'][2]['dof']})\n  WORD 3: {r['w3']} (b {r['c']['b'][0][1]:.2f} +- {r['c']['b'][1][1]:.2f}; company beyond its matter c {r['c']['bc'][0][2]:+.2f} +- {r['c']['bc'][1][2]:.2f})")
                for i in CL:
                    g = r["g"][i]
                    for a, n in enumerate(g["n"]): lm = D[arm][i][n]["lm"]; V = (6.674e-11 * g["H"][a] * 10 ** lm * 1.98847e30 * A0[foot]) ** .25 / 1e3; P(f"    class {i}, {n} companions: need {f2(g['q'][a], g['e'][a])}, holds {g['H'][a]:.1f} (at most {g['G'][a]:.1f}), need over held {np.exp(g['q'][a] - max(g['pr'][a], 0)) / g['H'][a]:.2f}, planted law reads {np.exp(g['pr'][a]):.2f}, ordinary halos {np.exp(g['hq'][a]):.1f}; {g['R'][a]}; law's speed on what it holds {V:.0f} km/s")
        json.dump(W, open(os.path.join(HC, "cnl1_words.json"), "w"), indent=1)
    if what == "rows":
        P(__doc__.split("speeds:")[0]); c = cat(); M = json.load(open(os.path.join(HC, "cnl1_words.json"))); T = {}; A = {a: real(a, c) for a in ("fresh", "cat")}; sub = lambda S, m: dict(S, w=S["w"] * m); up = {i: dict(GC[i], f=GC[i]["hi"], lo=GC[i]["f"]) for i in GC}; no = {i: dict(GC[i], f=[0.] * 6, lo=[0.] * 6, hi=[0.] * 6) for i in GC}
        R = [("each host once", dict(once=True), None, GC), ("pairs 50 to 300 kpc", dict(rmin=50.), None, GC), ("pairs 30 to 200 kpc", dict(rmax=200.), None, GC), ("within 1000 km/s", dict(W=1000.), None, GC), ("orbits leaning in (beta 0.3)", dict(beta=.3), None, GC), ("orbits leaning out (beta -0.3)", dict(beta=-.3), None, GC), ("red hosts", {}, lambda S: S["ss"] < -11, GC), ("blue hosts", {}, lambda S: S["ss"] > -11, GC), ("redshift below 0.10", {}, lambda S: S["z"] < .1, GC), ("redshift above 0.10", {}, lambda S: S["z"] >= .1, GC), ("counted to 90 per cent depth", {}, "deep", GC), ("sky half, declination above 15", {}, lambda S: S["de"] > 15, GC), ("sky half, below 15", {}, lambda S: S["de"] <= 15, GC), ("no gas", {}, None, no), ("gas at its upper end", {}, None, up), ("form B's exact halo", dict(kind="form"), None, GC)]
        for nm, k, m, g in R:
            k = dict(k); KIND[0] = k.pop("kind", "law")
            for arm in A:
                S = real(arm, c, q_=90) if m == "deep" else A[arm] if m is None else sub(A[arm], m(A[arm])); L = {int(i): x for i, x in json.load(open(J))[arm].items()} if (not k and m is None and KIND[0] == "law") else lads(S, nb=15, **k)
                for foot in FT:
                    r = allwords(L, arm, foot, g); b = M[f"{foot} {arm}"]; f = [w for w in ("w1", "w2", "w3") if r[w] != M[f"{foot} fresh"][w]]; T[f"{nm}|{arm}|{foot}"] = dict(w1=r["w1"], w2=r["w2"], w3=r["w3"], b=r["c"]["b"][0][1], R=r["g"][2]["R"], n=r["g"][2]["n"], q=r["g"][2]["q"], H=r["g"][2]["H"]); P(f"{nm}, {arm} [{foot}]: {r['w1']} | {r['w2']} ({r['g'][2]['law']:.0f} against {r['g'][2]['hal']:.0f}) | {r['w3']} (b {r['c']['b'][0][1]:.2f} +- {r['c']['b'][1][1]:.2f}); need " + ", ".join(f"{x}: {np.exp(y):.1f}" for x, y in zip(r["g"][2]["n"], r["g"][2]["q"])) + (f"   <- changes {f}" if f else "")); 
            KIND[0] = "law"
        KIND[0] = "ref"
        for arm in A:
            L = lads(A[arm], nb=8)
            for i in CL: P(f"baryons the reference layout would need, {arm}, class {i}: " + ", ".join(f"{n}: {np.exp(r['q']['canonical']):.1f} / {np.exp(r['q']['alt']):.1f}" for n, r in L[i].items()))
        KIND[0] = "law"
        for t in ("_up", "_dn"): S = real("fresh", c, moved=t); n = numbers(S); P(f"pairs with the companions moved by 6000 km/s ({t[1:]}): class 2 {n[2]}, class 1 {n[1]}")
        json.dump(T, open(os.path.join(HC, "cnl1_rows.json"), "w"), indent=1)
    open(os.path.join(HC, f"cnl1_{what}.out"), "w").write("\n".join(O) + "\n")
