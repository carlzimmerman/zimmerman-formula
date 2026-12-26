"""HBM5 step 3b: referee of the line term of sample C, straight from BRIEF.md points 1 to 6. Own rings, own marginalisation; steps follow each line's own brightness.
The noise level and correlation are each program's own (the brief leaves them to the writer), so what is judged is the calculation, not that choice.
usage: ref_line.py table WHICH(first|second) FINE(1|2) K N   |   ref_line.py score"""
import both, sys, os, json, numpy as np
from scipy.special import log_ndtr, i0e
from scipy.interpolate import CubicSpline
import pandas as pd
P = pd.read_csv(both.R + "/_external_data/hbm4/package/gas_profile.csv"); PX, PW = P.x.values, P.w.values; KP = float((P.w * P.X).sum()); INST = 11 / np.sqrt(8 * np.log(2)); CP = np.cos((np.arange(1440) + .5) * np.pi / 1440)
def grid(fine): return np.arange(0, 301, 2. / fine), np.linspace(4, 12, 12 * fine + 1), np.linspace(.02, 1.46, 12 * fine + 1)
def lines(us, SS, RT, need):
    """unit lines and their cos(phi) moment on 0.5 km/s, sampled at any speed later; need = |v| range"""
    vg = np.arange(-need, need + .1, .5); e = np.arange(-302.125, 302.2, .25); c = .5 * (e[1:] + e[:-1]); G = [np.exp(-.5 * ((c[:, None] - vg[None]) / np.hypot(s, INST)) ** 2) / np.hypot(s, INST) / np.sqrt(2 * np.pi) for s in SS]; w = np.repeat(PW, len(CP)) / len(CP); cw = w * np.tile(CP, len(PX)); T0 = np.empty((len(us), len(SS), len(RT), len(vg)), "f4"); T1 = np.empty_like(T0)
    for a, u in enumerate(us):
        for b, r in enumerate(RT):
            v = ((u * (1 - np.exp(-PX / r)))[:, None] * CP).ravel(); i = ((v - e[0]) / .25).astype(int); h0, h1 = np.bincount(i, w, len(c)), np.bincount(i, cw, len(c)); k = np.nonzero(h0)[0]; k = slice(k[0], k[-1] + 1)
            for s in range(len(SS)): T0[a, s, b] = h0[k] @ G[s][k]; T1[a, s, b] = h1[k] @ G[s][k]
    return vg, T0, T1
def marg(v, f, cz, rms, corr, ridge, fine):
    """ln of the line likelihood on (u, sig, rt), flux > 0, baseline, centre and lopsidedness summed with steps a quarter (fine 1) or an eighth (fine 2) of the peak's own width"""
    m = (np.abs(v - cz) <= 250) & np.isfinite(f); x, y = v[m] - cz, f[m]; dv = np.median(np.diff(v)); ix = np.concatenate([[0], np.cumsum(np.maximum(1, np.rint(np.diff(v[m]) / dv)))]).astype(int); l = np.abs(ix[:, None] - ix); C = np.where(l == 0, 1 + ridge, np.where(l == 1, corr[0], np.where(l == 2, corr[1], 0.))) * rms ** 2
    iL = np.linalg.inv(np.linalg.cholesky(C)); Q, _ = np.linalg.qr(iL @ np.stack([np.ones_like(x), x / 250], 1)); W = iL - Q @ (Q.T @ iL); yw = W @ y; vg, T0, T1 = LIN; shp = T0.shape[:3]; F0, F1 = T0.reshape(-1, len(vg)), T1.reshape(-1, len(vg))
    def at(c, sel):
        t = (x - c - vg[0]) * 2; i = t.astype(int); g = (t - i).astype("f4"); M = W.T.astype("f4"); X0 = (F0[sel][:, i] * (1 - g) + F0[sel][:, i + 1] * g) @ M; X1 = (F1[sel][:, i] * (1 - g) + F1[sel][:, i + 1] * g) @ M; return X0 @ yw, X1 @ yw, (X0 * X0).sum(1), (X0 * X1).sum(1), (X1 * X1).sum(1)
    best = np.full(len(F0), -np.inf); cb = np.zeros(len(F0)); A = np.linspace(-.5, .5, 11); al = np.arange(len(F0))
    for c in np.arange(-40, 40.1, 2.):
        r0, r1, a0, a1, a2 = at(c, al); q = ((r0[:, None] + A * r1[:, None]) / np.sqrt(a0[:, None] + 2 * A * a1[:, None] + A * A * a2[:, None])).max(1); q = np.where(q > 0, q * q / 2, 0); u = q > best; best[u] = q[u]; cb[u] = c
    top = best.max(); sel = np.nonzero(best > top - (25 if top < 150 else 120))[0]; near = np.nonzero(best > top - 8)[0]; j = near[best[near].argmax()]; dT = np.gradient(F0[j], .5); D = np.interp(x - cb[j], vg, dT); r0, r1, a0, a1, a2 = at(cb[j], np.array([j])); z = np.sqrt(2 * top); sc = np.sqrt(a0[0]) / np.sqrt(((W @ D) ** 2).sum()) / z; sa = np.sqrt(a0[0] / a2[0]) / z
    lo, hi = max(-40, cb[near].min() - 10 * sc - 2), min(40, cb[near].max() + 10 * sc + 2); n = int(np.ceil((hi - lo) / min(2., sc / (2 * fine)))) + 1; cs = np.linspace(lo, hi, n); wc = np.full(n, (hi - lo) / (n - 1)); wc[[0, -1]] /= 2
    na = int(np.ceil(1 / min(.1, sa / (2 * fine)))) + 1; A = np.linspace(-.5, .5, na); wa = np.exp(-.5 * (A / .25) ** 2); wa[[0, -1]] /= 2; wa /= wa.sum(); acc = np.zeros(len(sel))
    for c, w in zip(cs, wc):
        for s in range(0, len(sel), 20000):
            r0, r1, a0, a1, a2 = at(c, sel[s:s + 20000]); N = a0[:, None] + 2 * A * a1[:, None] + A * A * a2[:, None]; q = (r0[:, None] + A * r1[:, None]) / np.sqrt(N); acc[s:s + 20000] += w * (np.exp(.5 * q * q - best[sel[s:s + 20000]][:, None] + log_ndtr(q)) / np.sqrt(N)) @ wa
    full = np.log(np.maximum(acc, 1e-300)) + best[sel] - top; w = best[sel] < np.quantile(best[sel], .2); o = best - top + np.median((full - best[sel] + top)[w]); o[sel] = full; return o.reshape(shp), dict(top=top, centres=n, lop=na, kept=len(sel), sc=sc, sa=sa)
def lnnum(L, fine, d, lV, xR, y, k="C", dense=False):
    """ln of the line term of one galaxy: the integral over tilt, own speed, turbulence and rise is done over V sin i itself, so narrow lines are not missed"""
    us, SS, RT = grid(fine); M = L.max(axis=(1, 2)); g = np.nonzero(M > -18)[0]; a, b = max(g[0] - 1, 0), min(g[-1] + 1, len(us) - 1); wd = us[b] - us[a]; du, ns, nr, nt = (.1, 65, 25, 240) if dense and wd < 40 else (.25, 65, 25, 240) if dense and wd < 120 else (.5, 65, 25, 240) if dense else (.25, 49, 13, 120) if wd < 40 else (1., 33, 13, 120)
    ug = np.arange(us[a], us[b] + 1e-9, du); ug = ug[ug > 0]; sf, rf = np.linspace(4, 12, ns), np.linspace(.02, 1.46, nr); T = CubicSpline(us, L)(ug); T = CubicSpline(SS, T, axis=1)(sf); T = np.exp(np.minimum(CubicSpline(RT, T, axis=2)(rf), L.max() + 1.))
    ws = np.exp(-.5 * ((sf - d["sig0"]) / d["ts"]) ** 2); ws[[0, -1]] /= 2; wr = np.exp(-.5 * ((rf - d["rt0"]) / d["tr"]) ** 2); wr[[0, -1]] /= 2; ws /= ws.sum(); wr /= wr.sum(); th = (np.arange(nt) + .5) * np.pi / 2 / nt; si, ci = np.sin(th), np.cos(th); flat = si / si.sum(); q = np.sqrt(ci * ci * (1 - d["q0"] ** 2) + d["q0"] ** 2); ps = flat * q ** d["gg" + k]; ps /= ps.sum(); e = d["e" + k]; ri = y / e ** 2 * np.exp(-(y - 1 + q) ** 2 / 2 / e ** 2) * i0e(y * (1 - q) / e ** 2); wi = d["f"] * ps * ri + (1 - d["f"]) * (ps * ri).sum() * flat
    lv2 = 2 * lV + d["D"]; tot = 0.; V2 = (ug[:, None] / si) ** 2; ok = V2 > 1; J = 2 / (ug[:, None] * np.log(10)) * V2
    for r in range(nr):
        if wr[r] < 1e-9: continue
        rise = -2 * np.log10(1 - np.exp(-xR / rf[r]))
        for s in range(ns):
            w = ws[s] * wr[r]
            if w < 1e-9 or T[:, s, r].max() < 1e-12: continue
            X = V2 + KP * sf[s] ** 2; n = (np.log10(X) - rise - lv2) / d["s"]; p = np.exp(-.5 * n * n) / np.sqrt(2 * np.pi) / d["s"] * J / X * ok; tot += w * du * float(T[:, s, r] @ (p @ wi))
    # share of discs whose rotation is all taken by pressure: V = 1 km/s
    from scipy.special import ndtr
    X = 1 + KP * sf ** 2; T0 = np.exp(CubicSpline(RT, CubicSpline(SS, L[0], axis=0)(sf), axis=1)(rf)); fl = ndtr((np.log10(X)[:, None] + 2 * np.log10(1 - np.exp(-xR / rf))[None] - lv2) / d["s"]); tot += float((ws[:, None] * wr[None] * T0 * fl).sum() * wi.sum()); return np.log(max(tot, 1e-300))
def points(a):
    """the two fitted middles, then draws of both programs' step 1 chains"""
    E1 = both.R + "/_external_data/"; p1 = json.load(open(E1 + "hbm3/run_canonical_C_base.json"))["post"]; p2 = {k: v[1] for k, v in json.load(open(E1 + "hbm4/work/fit_canonical_main_C.json"))["pars"].items()}; mp = dict(sig0="sig", rt0="rt", ggC="gB", eC="eB", wA="wB"); o = [[p1[mp.get(n, n)][2] for n in a.names], [p2[n] for n in a.names]]
    for k in ("first", "second"): x = np.load(f"{both.W}/step1_{k}_canonical_C.npy").astype(float); o += list(x[np.random.default_rng(9).integers(len(x), size=3)])
    return np.array(o)
def setup():
    b = both.P2("C", "canonical"); g = b.data["C"]; a = both.P1("C", "canonical"); rows = a.h.hbm2.rows_C(); ex = 30 * g["S"] / g["W50"]; return a, b, g, dict(first=([a.h.errn(r, .03) for r in rows], (.668, .168), .02), second=(np.hypot(g["rms"], ex), (.659, .165), 0.))
def _one(z):
    which, fine, j, lV, xR, q, nm, pts = z; L = np.load(f"{both.W}/ref_{which}_{fine}_{j:02d}.npy").astype(float); return [lnnum(L, fine, dict(zip(nm, p)), lV, xR, 1 - q) for p in pts]
if __name__ == "__main__":
    a, b, g, NO = setup()
    if sys.argv[1] == "table":
        which, fine, k, n = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); LIN = lines(*grid(fine), 292); r, co, rg = NO[which]
        J = [j for j in np.argsort(-b.ld.sn(g, g["W50"])) if b.ld.sn(g, g["W50"])[j] >= 20] if fine > 1 else range(len(g["S"]))
        for j in J[k::n]:
            f = f"{both.W}/ref_{which}_{fine}_{j:02d}.npy"
            if os.path.exists(f): continue
            v, y = g["spec"][j][:2]; L, i = marg(v, y, g["cz"][j], r[j], co, rg, fine); np.save(f, L.astype("f4")); print(which, fine, j, g["id"][j], i, flush=True)
    else:
        from concurrent.futures import ProcessPoolExecutor
        pts = points(a); S1 = a.X["C"].S; J = range(len(g["S"])); out = {}
        for which, prog in (("first", a), ("second", b)):
            pr = np.array([prog.each(p)["Cnum"] for p in pts])
            J = range(len(g["S"]))
            for fine in (1, 2):
                if fine == 2: J = [j for j in J if os.path.exists(f"{both.W}/ref_{which}_2_{j:02d}.npy")]
                if not J: continue
                with ProcessPoolExecutor(4) as ex: pr = pr[:, J]; rf = np.array(list(ex.map(_one, [(which, fine, j, S1.V["canonical"][j], S1.xR[j], g["q"][j], a.names, pts) for j in J]))).T
                out[which, fine] = (pr, rf); x = pr - rf; x = x - x.mean(0); print(which, "steps", fine, "| program minus referee, summed over 44, constants off:", x.sum(1).round(2), "| second middle minus first middle %.2f" % (x[1] - x[0]).sum(), "| largest for one galaxy %.2f" % np.abs(x).max(), flush=True); w = np.argsort(-x.std(0))[:6]; print("    worst:", [(g["id"][J[j]], "SN %.0f" % b.ld.sn(g, g["W50"])[J[j]], "scatter %.2f" % x.std(0)[j]) for j in w])
            if (which, 2) in out: x = out[which, 1][1][:, J] - out[which, 2][1]; x = x - x.mean(0); print(which, "referee at two finenesses: largest for one galaxy %.3f, sum %s" % (np.abs(x).max(), x.sum(1).round(2)))
        import pickle; pickle.dump((pts, out), open(both.W + "/ref_line.pkl", "wb"))
