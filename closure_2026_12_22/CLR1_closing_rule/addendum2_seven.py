"""CLR1 addendum 2, after the fact, no vote: 7 per Mpc on the galaxy side, the gap between 6.3 and 8 (../CXC4_soft_clock_in_the_bullet/AMENDMENT_A7.md).
  python3 -W ignore -B addendum2_seven.py light THETA | clusters THETA | join
Light of lone galaxies and clusters by KWH1's own programs, unchanged, as in addendum2_between.py. 6.3 and 8 per Mpc run along and must give the stored numbers back. Then addendum2_rotation.py seven.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); KD = UP + "/KWH1_whole_halo_of_the_soft_clock"; MY = os.path.dirname(UP) + "/_external_data/clr1_between"; MU = (6.3, 7., 8.); THS = (.95, .8, .5, .4, .25); A = sys.argv[1:]
if A[0] == "light":
    MYTH = float(A[1]); MYMU = MU; sys.argv = ["x"]; sys.path.insert(0, KD); from kwh1_light import *; import kwh1_table as KT; TH = MYTH; MU = MYMU if TH >= .5 else tuple(sorted({7., *MU7}))          # kwh1_light brings a TH of its own; below 0.5 the reference is the best over all stiffnesses, as in addendum2_between.py
    if TH < .5: KT.STORE = K.STORE = MY
    F5.ONE_ = One(); D = Data(); CO = CP["CO"]; c = D.c; memo = {}; J = json.load(open(KD + "/kwh1_light_real.json")); t = {}; X_ = {}
    for nm, o in ROWS(c).items():
        key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
        if key not in memo: B = [D.bin(b, 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, {(f, m): [wmodel(f, m, TH, B[b]["h"]) for b in range(NB)] for f in FT for m in MU}
        B, M = memo[key]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15))
        for ft in FT:
            w0 = J["rows"][nm][ft]; q = {m: F(M[ft, m]) for m in MU}; best = min([w0["ORD"]["chi2"]] + [v["chi2"] for v in w0["W"].values()] + list(q.values())); t.setdefault(ft, {})[nm] = {m: math.sqrt(max(v - best, 0)) for m, v in q.items()}
            if nm == "main": z = F(M[ft, 7.], True); X_[ft + "|7"] = dict(N=[float(x) for x in z["N"]], X=[float(tab(TH)[0][j]) for j in z["X"]])
    R = {f: {"%g" % m: min(t[f][n][m] for n in t[f]) for m in MU} for f in FT}
    old = json.load(open(MY + "/light_%g.json" % TH)) if TH < .5 else {f: {"%g" % m: J["light"][f]["%g" % TH][J["mu"].index(m)] for m in (6.3, 8.)} for f in FT}; dif = {(f, m): R[f][m] - old[f][m] for f in FT for m in ("6.3", "8")}; print(TH, R, "differences from the stored numbers", dif); assert max(abs(x) for x in dif.values()) < .05
    json.dump(dict(R, fits=X_), open(MY + "/seven_light_%g.json" % TH, "w"))
if A[0] == "clusters":
    TH = float(A[1]); import numpy as np; sys.argv = ["x"]; sys.path.insert(0, KD); import kwh1_clusters as K; NAMES = K.NAMES; CC = {k: dict(c, core=150.) for k, c in K.load().items() if k in NAMES}; out = {}
    for f in K.A0:
        for mu in MU:
            r = []
            for outer in ("R500", "core"):
                a = np.array([K.A_of(CC[k], K.A0[f], mu, TH, outer=outer)[0] for k in NAMES]); n = []
                for i, k in enumerate(NAMES):
                    Mm, e, q = K.plant(CC[k], K.A0[f], mu, TH); z = dict(CC[k], M=Mm); w = [K.A_of(z, K.A0[f], mu, TH, K.draws(z, np.random.default_rng([K.SEED, i, j]), 300, mo), outer=outer)[:, 0] for j, mo in enumerate(("smooth", "common"))]; n.append((max(x.mean() for x in w), max(x.std() for x in w), abs(q - 1) < .01 and 150 < e < CC[k]["R200"]))
                off, sd, ok = (np.array([x[j] for x in n]) for j in range(3)); ok = ok.astype(bool); g = ok if ok.any() else np.ones(len(NAMES), bool); off, sd = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean()); r += [float(K.count(a[:, 0], off, sd)[0]), float(K.count(a[:, 0], off, sd, .3)[0])]
            out["%s|%g" % (f, mu)] = r; print(TH, f, mu, np.round(r, 2), flush=True)
    json.dump(out, open(MY + "/seven_clusters_%g.json" % TH, "w"))
if A[0] == "join":
    O = {}
    for th in THS:
        p, q = MY + "/seven_light_%g.json" % th, MY + "/seven_clusters_%g.json" % th
        if os.path.exists(p) and os.path.exists(q):
            l, c = json.load(open(p)), json.load(open(q))
            for f in ("canonical", "alt"): O["%s|%g|7" % (f, th)] = dict(light=l[f]["7"], clusters=c[f + "|7"], fit=l["fits"][f + "|7"], check={m: [l[f][m]] + c[f + "|" + m] for m in ("6.3", "8")})
    json.dump(O, open(H + "/addendum2_seven.json", "w"), indent=0); [print(k, "light %.2f, clusters %.2f (%.2f), by the core only %.2f" % (v["light"], *v["clusters"][:3])) for k, v in O.items()]
