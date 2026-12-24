#!/usr/bin/env python3
"""LWT1: is a line built from the atlas's half-light size the same as one built from SPARC's own star layout (3.6 micron)? The law in both; no measured speed or width enters.
python3 -B lwt1_sizes.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import lwt1_lib as L, lwt1_pre as F, numpy as np, os, csv, math
from lwt1_lib import L10, P
import apf1_light as LI
say, R = F.say, {}; M = P.meta(); names = {LI.key(n): n for n in M}; dS = L.donors("SPARC"); S = []
for x in csv.DictReader(open(LI.SGA)):
    k = LI.key(x["galaxy"]) if x["galaxy"] else ""
    if k not in names: continue
    n = names[k]; m = M[n]; f = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat"); q = LI.light(x)
    if not os.path.exists(f) or m["Q"] > 2 or m["MHI"] <= 0 or not q["a50"] > 0: continue
    d = np.loadtxt(f, ndmin=2); d = d[d[:, 0] > 0]
    if len(d) < 6: continue
    S.append(dict(n=n, d=d, ms=L10(m["L"] * .5), mg=L10(m["MHI"] * 1.33), Rm=m["Rd"], Ra=L.KD * q["a50"] * m["D"] * 1e3 / 206265, ser=LI.f(x["sersic"])))
c = {k: np.array([s[k] for s in S]) for k in ("ms", "mg", "Rm", "Ra", "ser")}; mb, x = L.xof(c["ms"], c["mg"]); rh = L.RH(c["mg"] - L.HE); pk = L.pick(dS, mb, x, K=1)[:, 0]; one = np.ones(len(S))
say(f"SPARC galaxies in the atlas: {len(S)}")
for ft in L.A0:
    V = []
    for i, s in enumerate(S):
        r = s["d"][:, 0]; b = .5 * s["d"][:, 4] ** 2 + .7 * s["d"][:, 5] ** 2; u = L.U * rh[i]; st = np.interp(u, r, b); o = u > r[-1]; st[o] = b[-1] * r[-1] / u[o]; o = u < r[0]; st[o] = b[0] * u[o] / r[0]; V.append(st)
    V = np.array(V); gas = L.G * 10 ** c["mg"][:, None] / rh[:, None] * (dS["w"][pk] @ L.PULL.T); a0 = L.A0[ft]; W = {}
    law = lambda b: .5 * (b + np.sqrt(b * b + 4 * a0 * L.U[None] * rh[:, None] * b)); w = dS["w"][pk]; W["SPARC's own star layout"] = law(np.maximum(V + gas, 1e-3))
    for lab, Rd in (("SPARC's own disc length", c["Rm"]), ("atlas size", c["Ra"])): W[lab] = L.curve(c["ms"], c["mg"], Rd, rh, w, a0)
    W["atlas size with bulges"] = L.curve(c["ms"], c["mg"], c["Ra"], rh, w, a0, np.clip((np.nan_to_num(c["ser"], nan=1.4) - 1) / 5, 0, .5)); q = {k: L10(L.width(L.line(L.turn(v, w, 9.), w, .9 * one))) for k, v in W.items()}; k = mb > 9; ref = q["SPARC's own star layout"]
    for lab in list(q)[1:]: p, e, s = F.robust((q[lab] - ref)[k], (mb - 10)[k], x[k], np.full(k.sum(), .005)); R[f"{ft}|{lab}"] = (float(p[2]), float(e[2]), float(p[0])); say(f"  [{ft:9s}] width built from {lab:24s} less width from SPARC's own star layout (n {int(k.sum())}): level {p[0]:+.4f}, lean on gas share {p[2]:+.4f} +- {e[2]:.4f}, spread {np.std((q[lab] - ref)[k]):.3f}")
p, e, _ = F.robust((L10(c["Ra"] / c["Rm"]))[k], (mb - 10)[k], x[k], np.full(k.sum(), .05)); say(f"  atlas disc length over SPARC's own: lean on gas share {p[2]:+.3f} +- {e[2]:.3f}, level {p[0]:+.3f}"); R["size lean"] = (float(p[2]), float(e[2]), float(p[0])); F.save("lwt1_sizes", R)
