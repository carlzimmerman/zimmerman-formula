#!/usr/bin/env python3
"""DSC1 after the fact (written after the frozen words were read; decides nothing): python3 -B dsc1_after.py
Where does the law's lead come from, and do halos catch up when they get more freedom?
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, math; sys.dont_write_bytecode = True
import dsc1 as D, apf1 as P, numpy as np
from scipy.stats import spearmanr
S = P.Out(); R = {}; OWN = D.OWN
def full(T, model, a0, free=(), wide=None, floor=3.3, tilt=1.0, es=1.0, one=False):
    """dsc1.fit re-linearised at its own best scales, with extra freedoms: 'a0' (law), 'dm', 'slope', 'dc' (halos) at width 1 dex"""
    x = np.log10(T["Ms"]) - 10.5; Rg = sorted(set(T["rung"])); keys = ["s", "g", "D"] + ([] if model == "law" else ["dm", "dc"]) + (["slope"] if "slope" in free else []) + (["a0"] if "a0" in free else []); pri = dict(D.PRI, slope=1.0, a0=1.0); pri.update({k: 1.0 for k in free}); pr = np.array([pri[k] for k in keys] + [D.RUNG] * len(Rg)); p = np.zeros(len(pr)); own = np.full(len(Rg), 0.04); G = [np.ones(len(x), bool)] * 1 if one else [T["rung"] == q for q in Rg]; own = own[:len(G)]; h = 0.02
    def F(p):
        q = dict(zip(keys, p)); off = np.zeros(len(x))
        for j, r in enumerate(Rg): off[T["rung"] == r] = p[len(keys) + j]
        kw = dict(s=q["s"] + off, g=q["g"], D=q["D"])
        if model != "law": kw.update(dm=q["dm"] + q.get("slope", 0) * x, dc=q["dc"])
        return D.fore(T, model, a0 * 10 ** q.get("a0", 0.0), **kw)
    y = np.log10(T["V"])
    def errs(p): J = np.stack([(F(p + h * e) - F(p - h * e)) / (2 * h) for e in np.eye(len(p))], 1); ds, dg, dD = (J[:, keys.index(k)] for k in "sgD"); v = np.maximum(T["eV"], floor) / T["V"] / P.LN; inc = tilt * T["einc"] * math.pi / 180 / np.tan(np.radians(np.clip(T["inc"], 20, 85))) / P.LN; return J, v ** 2 + inc ** 2 + (ds * T["es"] * es) ** 2 + (dg * T["eg"]) ** 2 + (dD * T["eD"]) ** 2
    e2 = errs(np.zeros(len(pr)))[1]                     # errors held at the forecast as it stands, as in the rules
    def scat(r): return np.array([OWN[int(np.argmin((r[k] ** 2 / (e2[k][None, :] + OWN[:, None] ** 2) + np.log(e2[k][None, :] + OWN[:, None] ** 2)).sum(1)))] for k in G])
    def cost(p):
        r = y - F(p); o = scat(r); w = e2.copy()
        for j, k in enumerate(G): w[k] += o[j] ** 2
        return float((r * r / w + np.log(w)).sum() + ((p / pr) ** 2).sum()), o, w
    best = (1e99, None, None)
    for dm0, sl0, dc0 in ([(0, 0, 0)] if not free or model == "law" else [(0, 0, 0), (0.3, 0, 0), (-0.3, 0, 0), (0, -0.4, 0), (0, 0.3, 0), (0.2, -0.3, -0.2), (0.2, -0.2, 0.2)]):      # several starts, only downhill steps
        p = np.zeros(len(pr))
        for k, v0 in (("dm", dm0), ("slope", sl0), ("dc", dc0)):
            if k in keys and k in free: p[keys.index(k)] = v0
        c, own, w = cost(p); lam = 1e-3
        for _ in range(60):
            J = errs(p)[0] * pr; g = (J.T / w) @ (y - F(p)) - p / pr; M_ = (J.T / w) @ J + np.eye(len(p)); step = np.linalg.solve(M_ + lam * np.diag(np.diag(M_)), g) * pr; c2, o2, w2 = cost(p + step)
            if c2 < c: gain = c - c2; p, c, own, w, lam = p + step, c2, o2, w2, max(lam / 5, 1e-6)
            else: gain = 1; lam *= 6
            if gain < 1e-4 or lam > 1e6: break
        if c < best[0]: best = (c, p.copy(), own.copy())
    _, p, own = best
    r = y - F(p); w = e2.copy()
    for j, k in enumerate(G): w[k] += own[j] ** 2
    t = r * r / w + np.log(w); return dict(m2=float(t.sum() + ((p / pr) ** 2).sum()), by={q: float(t[T["rung"] == q].sum()) for q in Rg}, pull=float(((p / pr) ** 2).sum()), own=dict(zip(Rg, own.tolist())), p=dict(zip(keys, p.round(3).tolist())), r=r, w=w, rms={q: float(np.std(r[T["rung"] == q])) for q in Rg})
T = D.rungs(); a = P.A0["canonical"]; law = full(T, "law", a); S("Canonical unless said. Spread left over after the best shared scales (rms in dex, by rung), and the law's lead by rung")
for k in D.FAIR:
    f = full(T, k, a); R[k] = f; S(f"  {k:9s} lead {f['m2'] - law['m2']:+6.1f} = " + " ".join(f"{q} {f['by'][q] - law['by'][q]:+.1f}" for q in f["by"]) + f", scales {f['pull'] - law['pull']:+.1f}; rms " + " ".join(f"{q} {v:.3f} (law {law['rms'][q]:.3f})" for q, v in f["rms"].items()) + "; own " + " ".join(f"{q} {v:.3f} ({law['own'][q]:.3f})" for q, v in f["own"].items()))
S("\nHalos given more: their overall mass, the slope of mass with star mass, and concentration free (width 1 dex each)"); la = full(T, "law", a, free=("a0",)); S(f"  law with a0 free: {la['m2'] - law['m2']:+.1f}, a0 {9.36e-11 * 10 ** la['p']['a0']:.2e} m/s2; scales {la['p']}")
for sub in ("all rungs", "without SPARC", "SPARC alone", "Apertif alone", "giants alone"):
    k0 = {"all rungs": T["rung"] != "", "without SPARC": T["rung"] != "S", "SPARC alone": T["rung"] == "S", "Apertif alone": T["rung"] == "P", "giants alone": T["rung"] == "A"}[sub]; t = {q: v[k0] for q, v in T.items()}; l = full(t, "law", a); l2 = full(t, "law", P.A0["alt"]); o = []
    for k in D.FAIR: f, g = full(t, k, a), full(t, k, a, free=("dm", "slope", "dc")); o.append(f"{k} {f['m2'] - l['m2']:+.1f} / free {g['m2'] - l['m2']:+.1f}"); R[f"{sub}|{k}"] = [f["m2"] - l["m2"], g["m2"] - l["m2"], g["p"]]
    S(f"  {sub:14s} ({int(k0.sum())}): " + "; ".join(o) + f"; law alt - canonical {l2['m2'] - l['m2']:+.1f}")
for sub in R:
    if "|" in sub: assert R[sub][1] <= R[sub][0] + 0.05, sub      # more freedom can never fit worse
S("\nThe errors changed (lead over count, moster, behroozi, lensing)")
for lab, kw in (("as in the rules", {}), ("speed floor 8 km/s", dict(floor=8.0)), ("tilt errors x2", dict(tilt=2.0)), ("tilt errors x0.5", dict(tilt=0.5)), ("star mass errors x0.5", dict(es=0.5)), ("star mass errors x1.7", dict(es=1.7)), ("one own scatter", dict(one=True))): l = full(T, "law", a, **kw); v = [full(T, k, a, **kw)["m2"] - l["m2"] for k in D.FAIR]; R["errors|" + lab] = v; S(f"  {lab:24s} " + " ".join(f"{q:+.1f}" for q in v))
S("\nWhat the misses go with (rank correlation, chance), after a straight line in log star mass is taken out of both; SPARC and Apertif")
k = T["rung"] != "A"; lm = np.log10(T["Ms"])[k]; out = lambda v: v - np.polyval(np.polyfit(lm, v, 1), lm); V = dict(radius=np.log10(T["r"])[k], own_pull=np.log10(np.maximum(T["st"] + T["gs"], 1) / T["r"])[k], gas_share=(T["Mg"] / (T["Mg"] + T["Ms"]))[k])
for m, f in [("law", law)] + [(q, R[q]) for q in D.FAIR]: S(f"  {m:9s} " + "; ".join(f"{n} {spearmanr(out(v), out(f['r'][k]))[0]:+.2f} ({spearmanr(out(v), out(f['r'][k]))[1]:.1e})" for n, v in V.items()))
j = np.argsort(-(R["behroozi"]["r"] ** 2 / R["behroozi"]["w"] - law["r"] ** 2 / law["w"]))[:8]; S("\nGalaxies most for the law against behroozi: " + ", ".join(f"{T['n'][i]} ({T['rung'][i]})" for i in j))
for q in R.values():
    if isinstance(q, dict): q.pop("r", None); q.pop("w", None)
D.save(R, S, "dsc1_after")
