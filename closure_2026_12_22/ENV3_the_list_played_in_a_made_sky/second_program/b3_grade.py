#!/usr/bin/env python3
"""Section 7: ordinary halos, the larger of law and halo, and the law alone, on the published 48 numbers with the made surroundings of the list. -> b3_grade.out / .json
Own terms lens by lens from enclosed masses. The gate's masses: made lenses ranked by star mass inside a bin take the gate's own spread of masses (stars and gas). Row "masses": shifted per bin to NWT32R's setting A."""
from b3_sec5 import *; import contextlib, io
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LINE = 73.68; GN = 6.6743e-11 * 1.98847e30 / 3.0857e22 ** 2
sys.path.insert(0, os.path.join(NWT, "NWT31R_blind_review"))
P = Out("b3_grade"); J = json.load(open(os.path.join(HERE, "b3_sec5.json"))); words = J["word"] != "NOT GOOD ENOUGH"; A = J["A"] if J["word"] == "GOOD AFTER ONE NUMBER" else 1.
import step3lib as G
c4 = {}
for f in A0: q = G.FEET.index(f); a, b, h, p = G.K.parts(q, lambda Mb, r: G.law(Mb, np.maximum(r, 1e-9), f)); c4[f] = (G.K.chi2(a + b + h + p), a)
P("control 4 (law alone, the gate's harness with its own neighbours): " + " / ".join(f"{c4[f][0]:.1f}" for f in A0) + " against 127.0 / 95.1; form B not part of this program")
M = Made(); L = np.where(M.wL > 0)[0]; wt = (M.wL * M.wl)[L]; bn = M.b[L]; cone = M.cone[L]; lnR = np.log(RR)[None] + np.log(M.fr[L])[:, None]; kr = M.kr[L]; st = M.sat[L]; z = np.load(os.path.join(W, "sums.npz")); Tc, wc = z["T"][:, 1], z["w"][:, 1]
lgl, WL = G.K.Z["lgl"], G.K.Z["WL"]; lb = np.zeros(len(L))
for b in range(4): q = np.where(bn == b)[0]; o = q[np.argsort(M.lm[L][q], kind="stable")]; c = (np.cumsum(wt[o]) - .5 * wt[o]) / wt[o].sum(); g = np.r_[0, np.cumsum(WL[:, b])]; g /= g[-1]; k = np.r_[True, np.diff(g) > 0]; lb[o] = np.interp(c, g[k], np.r_[lgl[0] - .025, lgl + .025][k])
r32 = json.load(open(os.path.join(NWT, "NWT32R_blind_review", "r32_grade.json"))); dA = np.array(r32["pub+0.0"]["pull"]) - np.array(r32["stored"]["pull"]); dB = np.array(r32["noE+0.0"]["pull"]) - np.array(r32["stored"]["pull"]); P("mean log mass the gate's lenses get here:", fm([np.log10(np.average(10 ** lb[bn == b], weights=wt[bn == b])) for b in range(4)]), "| gate:", fm(r32["stored"]["pull"]), "| shift to NWT32R's setting A", fm(dA, 3), "and B", fm(dB, 3))
HS = {}
def halos(cf):
    if cf not in HS: HS[cf] = (np.array([halo_m3(10 ** x, cf) / 10 ** x for x in LMH]), np.array([halo_m3(10 ** x, cf, soft=False) / 10 ** x for x in LMH]))
    return HS[cf]
mh, mp, d3, mhost = M.m[L], M.mp[L], M.d3[L], M.mh[L]; H1 = halos(1.)[0]; ih, fh = lin(np.log10(np.maximum(mhost, 1e10)), LMH[0], .1, len(LMH)); ir, fr = lin(np.log(np.maximum(d3, 1e-3)), np.log(RS3[0]), np.log(RS3[1] / RS3[0]), len(RS3))
mind = mhost * ((H1[ih, ir] * (1 - fr) + H1[ih, ir + 1] * fr) * (1 - fh) + (H1[ih + 1, ir] * (1 - fr) + H1[ih + 1, ir + 1] * fr) * fh); rho = np.where(st & (d3 > 0), 3 * mind / np.maximum(d3, 1e-3) ** 3, 0.)
def own(th, f, dlg, cut, cf):
    """per cone and bin weighted sums of the lens's own term"""
    o = np.zeros((24, 4, 15)); Hc, Hn = halos(cf); q0 = A0[f] / GN if f else 0; R2 = RS3 ** 2; mat = (lambda a: (a[0] - a[1]).T)(_mt()); 
    for i in range(0, len(L), 4000):
        s = slice(i, i + 4000); Mb = 10 ** (lb[s] + dlg[bn[s]])[:, None]; n = Mb.shape[0]; X = 0.
        if th != "ordinary":
            X = .5 * Mb + np.sqrt(.25 * Mb ** 2 + Mb * q0 * R2)
            if cut: out = X < rho[s][:, None] * RS3 ** 3; first = np.where(out.any(1), out.argmax(1), len(RS3) - 1); X = np.minimum(X, X[np.arange(n), first][:, None])
        if th != "law":
            a, g = lin(np.log10(mh[s]), LMH[0], .1, len(LMH)); m = mh[s][:, None]; dark = np.maximum(m - Mb, 0); C = (Hc[a] * (1 - g)[:, None] + Hc[a + 1] * g[:, None]) * dark
            if cut: k = np.where(st[s])[0]; a, g = lin(np.log10(mp[s][k]), LMH[0], .1, len(LMH)); u = mp[s][k][:, None] * (Hn[a] * (1 - g)[:, None] + Hn[a + 1] * g[:, None]); C[k] = np.minimum(u, m[k]) * dark[k] / m[k]
            C = C + Mb; X = np.maximum(X, C)
        e = shift(X @ mat, lnR[s]) * kr[s][:, None] * wt[s][:, None]; key = cone[s] * 4 + bn[s]
        for j in range(15): o[..., j] += np.bincount(key, weights=e[:, j], minlength=96).reshape(24, 4)
    return o
def _mt():
    import b3lib; return b3lib._mats(RG)
Z0 = np.zeros(4); IX = G.K.IX; D = G.K.d; COV = G.K.Z["COV"]; ROWS = {"main": (Z0, True, 1., (3, 4, 5)), "NWT32R's masses (A)": (dA, True, 1., (3, 4, 5)), "satellites not cut": (Z0, False, 1., (3, 4, 5)), "no matter outside halos": (Z0, True, 1., (3, 4)), "concentration x 0.8": (Z0, True, .8, (5, 8)), "concentration x 1.2": (Z0, True, 1.2, (5, 11)), "NWT32R's setting B (information)": (dB, True, 1., (3, 4, 5))}
def grade(o, env):
    t = o + A * Tc[:, :, list(env)].sum(2); f = lambda k: (t[k].sum(0) / wc[k].sum(0)[:, None]).ravel(); al = np.arange(24); m = f(al); r = np.array([f(al[al != k]) for k in al]); r -= r.mean(0); C = COV + 23 / 24 * r.T @ r; d = D - m; g = lambda q: float(d[q] @ np.linalg.solve(C[np.ix_(q, q)], d[q])); return g(IX), m, [g(IX[IX // 15 == b]) for b in range(4)], [g(np.array([i for i in IX if i % 15 in r_])) for r_ in RNG.values()], d / np.sqrt(np.diag(C))
R = {}
if not words: P("section 5 says NOT GOOD ENOUGH: the numbers below are information, without words")
P(f"surroundings of the list times {A:.3f}; line {LINE}")
for th, feet in (("ordinary", (None,)), ("larger", A0), ("law", A0)):
    for f in feet:
        nm = {"ordinary": "ordinary halos", "larger": "larger of law and halo", "law": "law alone"}[th] + (f", {f}" if f else ""); q = {}
        for rn, (dl, cut, cf, env) in ROWS.items():
            if th == "law" and cf != 1.: o = own(th, f, dl, cut, 1.)
            else: o = own(th, f, dl, cut, cf)
            q[rn] = grade(o, env)
        x = {k: v[0] for k, v in q.items()}; rw = [v for k, v in x.items() if k not in ("main", "NWT32R's setting B (information)")]; ok = [v <= LINE for v in rw]; word = "MEETS THE LINE" if x["main"] <= LINE and sum(ok) >= len(ok) / 2 else "MISSES THE LINE" if x["main"] > LINE and sum(ok) <= 1 else "TURNS ON THE CHOICES"
        P(f"\n{nm}: {x['main']:.1f}" + (f" -> {word}" if words else "") + " | " + "; ".join(f"{k} {v:.1f}" for k, v in x.items() if k != "main")); v = q["main"]; P(f"   by mass bin {fm(v[2],1)} (12 each); by range 0.05-0.4, 0.4-1.1, 1.1-2.6 Mpc {fm(v[3],1)} (20, 16, 12 numbers)")
        for b in range(4): P(f"   bin {b+1} model {fm(v[1].reshape(4,15)[b,3:])} | data less model in errors {fm(v[4].reshape(4,15)[b,3:],1)}")
        R[nm] = dict(chi2=x, word=word if words else None, bins=v[2], ranges=v[3])
json.dump(dict(A=A, grades=R, control4={f: c4[f][0] for f in A0}), open(os.path.join(HERE, "b3_grade.json"), "w"), indent=1); P.save()
