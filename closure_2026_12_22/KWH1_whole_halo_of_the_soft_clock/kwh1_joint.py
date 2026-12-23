"""KWH1 step 6: the words of section 5. Reads kwh1_light_real.json, kwh1_pairs_run.json, kwh1_pairs_yuk.json, kwh1_clusters_run_*.json; the price from SPARC with CLF3's rule (a). No new fit. python3 -B kwh1_joint.py"""
import json; from kwh1_table import *; LG = []; FT = ("canonical", "alt"); TH3 = (.8, .5, .95); GMS = 6.6743e-11 * 1.98892e30; KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); rM = lambda M, f: np.sqrt(GMS * M / A0[f]) / KPC; NM_ = int((MT < 1).sum()); LMT = np.log(MT[:NM_])
def P(s=""): print(s, flush=True); LG.append(s)
R = lambda n: json.load(open(f"{HERE}/{n}.json")); LI, PA, PY = R("kwh1_light_real"), R("kwh1_pairs_run"), R("kwh1_pairs_yuk"); MU = LI["mu"]; CL = {(f, th): R(f"kwh1_clusters_run_{f}_{th:g}") for f in FT for th in TH3}
gal = lambda t: "OPEN AGAIN" if t < 3 else "ONLY STRAINED" if t < 5 else "STAYS SHUT"; allw = lambda t: "ONE WINDOW" if t < 3 else "STRAINED" if t < 5 else "SHUT"
# ---- SPARC, CLF3's sample and masses
D_ = os.path.join(REPO, "real_research", "data"); SP = {}; GA = []
for line in open(D_ + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; SP[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Q=v[16])
    except ValueError: pass
for n, q in SP.items():
    f = f"{D_}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, comments="#", ndmin=2); a = a[a[:, 1] > 0]; GA.append(((.5 * q["L"] + 1.33 * q["HI"]) * 1e9, a[-1, 0]))
GA = np.array(GA); _c = {}
def core(M, X, f, mu, th):
    """core radius in kpc and depth of the dip for ordinary mass M and share X"""
    if th not in _c: z = [np.load(f"{STORE}/w_{th:g}_{i:03d}.npz")["o"] for i in range(NM_)]; _c[th] = np.array(z)
    r = rM(M, f); i = int(np.argmin(abs(LMT - np.log(np.clip(mu / 1e3 * r, MT[0], MT[NM_ - 1]))))); o = _c[th][i]; k = np.flatnonzero(np.isfinite(o[:, 1])); j = k[np.argmin(abs(np.log(o[k, 6] / X)))]; return o[j, 2] * r, o[j, 5], o[j, 3] * r, o[j, 1] * r
def largest(M, f, mu, th):
    core(M, 1., f, mu, th); r = rM(M, f); i = int(np.argmin(abs(LMT - np.log(np.clip(mu / 1e3 * r, MT[0], MT[NM_ - 1]))))); return np.nanmax(_c[th][i][:, 2]) * r
MID = (10.5, 10.85, 11.1, 11.35)                                        # middle star mass of CLF5's four bins
def price(f, mu, th, fac=1.):
    v = LI["rows"]["main"][f]["W"][f"{mu:g}|{th:g}"]; lb = np.array(MID) + np.log10(v["N"]); lx = np.log(np.array(v["X"]) * fac); q = [core(M, float(np.exp(np.interp(np.log10(M), lb, lx))), f, mu, th) for M in GA[:, 0]]; rc = np.array([x[0] for x in q]); big = np.array([largest(M, f, mu, th) for M in GA[:, 0]]); return (GA[:, 1] > rc).mean(), (GA[:, 1] > big).mean(), np.median([x[1] for x in q]), v, [core(10 ** b, x, f, mu, th) for b, x in zip(lb, np.exp(lx))]
J = {}; P(f"{len(GA)} SPARC galaxies of CLF3's sample")
for f in FT:
    g = {}; tab = {}
    for th in TH3:
        for i, m in enumerate(MU): tab[m, th] = dict(l=LI["light"][f][f"{th:g}"][i], l60=LI["light"][f][f"{th:g}|60"][i], p=PA["S"][f"{f}|{th:g}"][i], c=CL[f, th][f"{m:g}"]["C"], c3=CL[f, th][f"{m:g}"]["C3"], y=PY["S"][f"{f}|0.8"][i])      # the push with (1 + mu d) exp(-mu d) does not depend on theta
    P(f"\n{f}: theta, mu | light | pairs | T | clusters | T3")
    for (m, th), v in tab.items(): v["T"] = float(np.hypot(v["l"], v["p"])); v["T3"] = float(np.hypot(v["T"], v["c"])); P(f"  {th:g} {m:5g} | {v['l']:5.2f} | {v['p']:.2f} | {v['T']:5.2f} | {v['c']:5.2f} | {v['T3']:5.2f}")
    bt, b3 = min(tab, key=lambda k: tab[k]["T"]), min(tab, key=lambda k: tab[k]["T3"]); T, T3 = tab[bt]["T"], tab[b3]["T3"]; ch = {}
    alt = {"theta 0.8 only": (lambda v: v["T"], lambda v: v["T3"], (.8,)), "common cluster error 0.3": (lambda v: v["T"], lambda v: np.hypot(v["T"], v["c3"]), TH3), "push with (1 + mu d) exp(-mu d)": (lambda v: np.hypot(v["l"], v["y"]), lambda v: np.hypot(np.hypot(v["l"], v["y"]), v["c"]), TH3), "X to 60": (lambda v: np.hypot(v["l60"], v["p"]), lambda v: np.hypot(np.hypot(v["l60"], v["p"]), v["c"]), TH3)}
    for n, (a, b, ths) in alt.items(): x, y = min(a(v) for k, v in tab.items() if k[1] in ths), min(b(v) for k, v in tab.items() if k[1] in ths); ch[n] = (float(x), float(y)); P(f"  {n}: T {x:.2f} {gal(x)}{' CHANGES' if gal(x) != gal(T) else ''}; T3 {y:.2f} {allw(y)}{' CHANGES' if allw(y) != allw(T3) else ''}")
    fg = [n for n, v in ch.items() if gal(v[0]) != gal(T)]; f3 = [n for n, v in ch.items() if allw(v[1]) != allw(T3)]; out = {}
    for nm, k in (("galaxies", bt), ("everything", b3)):
        s, big, dip, v, cs = price(f, *k); h = price(f, *k, fac=.5)[0]; out[nm] = dict(best=k, beyond=float(s), beyond_largest=float(big), dip=float(dip)); P(f"  best for {nm}: mu {k[0]:g}, theta {k[1]:g}; N {np.round(v['N'], 2).tolist()}, X {np.round(v['X'], 1).tolist()}"); P("    halos of the four bins, kpc: " + "; ".join(f"core {a:.0f}, shell {b:.0f} to {e:.0f}, pull in the gap down to {q:.2f} of the law's" if b > 0 else f"core {a:.0f}, no shell" for a, q, b, e in cs)); P(f"    SPARC: last point beyond the core {100 * s:.1f} per cent (with half the X {100 * h:.1f}; with the largest core the equations allow {100 * big:.1f}); line 5; middle dip {dip:.2f}")
    mk = lambda nm: " [ROTATION CURVES AGAINST]" if out[nm]["beyond"] > .05 else ""; w1, w3 = gal(T) + mk("galaxies"), allw(T3) + mk("everything"); J[f] = dict(T=T, T3=T3, galaxies=w1, everything=w3, fragile_galaxies=fg, fragile_everything=f3, best=out, rows=ch, table=[[*k, *v.values()] for k, v in tab.items()])
    P(f"WORD {f}, galaxies: {w1}{', FRAGILE (' + ', '.join(fg) + ')' if fg else ''}; least T {T:.2f} at mu {bt[0]:g}, theta {bt[1]:g}"); P(f"WORD {f}, everything: {w3}{', FRAGILE (' + ', '.join(f3) + ')' if f3 else ''}; least T3 {T3:.2f} at mu {b3[0]:g}, theta {b3[1]:g}")
P("\nTermination line: KWH1; " + END); json.dump(J, open(HERE + "/kwh1_joint.json", "w"), indent=0); open(HERE + "/kwh1_joint.out", "w").write("\n".join(LG) + "\n")
