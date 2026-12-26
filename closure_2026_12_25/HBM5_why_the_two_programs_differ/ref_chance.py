"""HBM5 step 3a: referee of the chance to be found, straight from BRIEF.md points 1, 2, 5, 6, 7: random galaxies, no grid in speed, tilt, turbulence or rise.
Only the width of a model line comes from a table (own code, u every 1 km/s, 33 turbulences, 49 rises), checked against direct lines at random points."""
import both, sys, json, numpy as np
from scipy.special import ndtr
from scipy.stats import qmc, norm
import pandas as pd
P = pd.read_csv(both.R + "/_external_data/hbm4/package/gas_profile.csv"); PX, PW = P.x.values, P.w.values; KP = float((P.w * P.X).sum())
UU, SS, RT = np.arange(0, 701.), np.linspace(4, 12, 33), np.linspace(.02, 1.46, 49); CP = np.cos((np.arange(720) + .5) * np.pi / 720)
def width(u, sig, rt, inst=0.):
    """full width between the outermost half-peak points of a symmetric line, from the rings themselves"""
    s = np.hypot(sig, inst); e = np.arange(-u - 1, u + 1.26, .25); a = u * (1 - np.exp(-PX / rt)); h = np.histogram((a[:, None] * CP).ravel(), e, weights=np.repeat(PW, len(CP)))[0]; c = .5 * (e[1:] + e[:-1]); k = h > 0
    v = np.arange(0, u + 5 * s, .5); T = np.exp(-.5 * ((v[:, None] - c[k][None]) / s) ** 2) @ h[k]; j = np.where(T >= .5 * T.max())[0][-1]
    g = np.linspace(v[j], v[j] + .5, 51); T2 = np.exp(-.5 * ((g[:, None] - c[k][None]) / s) ** 2) @ h[k]; return 2 * float(np.interp(-.5 * T.max(), -T2, g))
def table():
    import os; from concurrent.futures import ProcessPoolExecutor
    f = both.W + "/ref_width.npy"
    if not os.path.exists(f):
        us = np.concatenate([np.arange(0, 60, 1.), np.arange(60, 151, 3.), np.arange(160, 701, 20.)])
        with ProcessPoolExecutor(4) as ex: T = np.array(list(ex.map(_row, us)))
        np.save(f, T); np.save(both.W + "/ref_width_u.npy", us)
    return np.load(both.W + "/ref_width_u.npy"), np.load(f)
def _row(u): return [[width(u, s, r) for r in RT[::2]] for s in SS[::4]]
def make():
    from scipy.interpolate import RegularGridInterpolator
    us, T = table(); return RegularGridInterpolator((us, SS[::4], RT[::2]), T, method="linear", bounds_error=False, fill_value=None)
def tn(q, m, s, a, b): lo, hi = ndtr((a - m) / s), ndtr((b - m) / s); return m + s * norm.ppf(lo + q * (hi - lo))
def lnZ(d, k, S, lV, xR, WI, n=17, own=True, order="brief", seed=0):
    """ln of the mean chance, one value per galaxy (sample C). own: width at each galaxy's own turbulence and rise (the brief) or at the middle ones; order: scatter before or after pressure support"""
    q = qmc.Sobol(5, seed=seed).random_base2(n); sg, rt = tn(q[:, 0], d["sig0"], d["ts"], 4, 12), tn(q[:, 1], d["rt0"], d["tr"], .02, 1.46); z = norm.ppf(np.clip(q[:, 2], 1e-9, 1 - 1e-9))
    c = np.linspace(0, 1, 4001); pq = np.sqrt(c * c * (1 - d["q0"] ** 2) + d["q0"] ** 2) ** d["gg" + k]; F = np.concatenate([[0], np.cumsum(.5 * (pq[1:] + pq[:-1]))]); ci = np.where(q[:, 3] < d["f"], np.interp(q[:, 4], F / F[-1], c), q[:, 4]); si = np.sqrt(1 - ci * ci); o = []
    for j in range(len(S)):
        lv2 = 2 * lV[j] + d["D"]; rise = 1 / (1 - np.exp(-xR[j] / rt)) ** 2
        V2 = 10 ** (lv2 + d["s"] * z) * rise - KP * sg ** 2 if order == "brief" else np.maximum(10 ** lv2 * rise - KP * sg ** 2, 1) * 10 ** (d["s"] * z)
        u = np.sqrt(np.maximum(V2, 1)) * si; w = WI(np.stack([u, sg if own else np.full_like(u, d["sig0"]), rt if own else np.full_like(u, d["rt0"])], 1)); o.append(np.log(np.mean(ndtr((np.log10(S[j]) - .5 * np.log10(w) + 1.207 + d["dA"]) / d["wA"]))))
    return np.array(o)
if __name__ == "__main__":
    WI = make(); r = np.random.default_rng(5); e = [WI([[u, s, t]])[0] / width(u, s, t) - 1 for u, s, t in zip(r.uniform(0, 200, 40), r.uniform(4, 12, 40), r.uniform(.03, 1.4, 40))]; print("width table against direct lines: mean %+.4f, largest %.4f" % (np.mean(e), np.max(np.abs(e))))
    a, b = both.P1("C", "canonical"), both.P2("C", "canonical"); E1 = both.R + "/_external_data/"; p1 = json.load(open(E1 + "hbm3/run_canonical_C_base.json"))["post"]; p2 = {k: v[1] for k, v in json.load(open(E1 + "hbm4/work/fit_canonical_main_C.json"))["pars"].items()}; mp = dict(sig0="sig", rt0="rt", ggC="gB", eC="eB", wA="wB")
    S1 = a.X["C"].S; S, lV, xR = 10 ** S1.lS, S1.V["canonical"], S1.xR
    for n, v in (("first", [p1[mp.get(n, n)][2] for n in a.names]), ("second", [p2[n] for n in a.names])):
        d = dict(zip(a.names, v)); z1, z2 = a.each(v)["CZ"], b.each(v)["CZ"]; z = lnZ(d, "C", S, lV, xR, WI); zc = lnZ(d, "C", S, lV, xR, WI, n=15, seed=3); print(f"middle of the {n}: sum over 44 of ln Z  referee {z.sum():.3f} (other draws {zc.sum():.3f}) | first program {z1.sum():.3f} | second {z2.sum():.3f}")
        print("   referee with the first program's shortcuts: widths at the middle %.3f, scatter after %.3f, both %.3f" % tuple(lnZ(d, "C", S, lV, xR, WI, n=15, own=o, order=k).sum() for o, k in ((False, "brief"), (True, "after"), (False, "after"))))
