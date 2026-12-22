"""RLH1: what would tell the law's cloud from a cloud in a halo? Same hydrogen mass, different size and centre. Usage: python3 -I rlh1_tell_apart.py"""
import sys, os, math, json
L = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
eta = {u: share(u, "A")[0] for u in UVB}; n0 = np.geomspace(1e-3, .5, 60); R = {}
def halo_at(c, want, u, f):
    global CS2; keep = CS2; CS2 = keep / f; lo, hi = 8.8, 11.2
    for _ in range(26): m = (lo + hi) / 2; r, y, _ = nfw(10 ** m, c); q = Cloud(r, y, eta[u]); lo, hi = (m, hi) if q.M < want else (lo, m)
    CS2 = keep; return 10 ** m, q, r, y
def cols(r, y, b): n = np.exp(y) * (y > math.log(NBAR) + 1e-9); q = np.sqrt(b * b + Z ** 2); return 2 * KPC * np.sum((lambda v: (v[1:] + v[:-1]) / 2)(np.interp(np.log(q), np.log(r), n, right=0)) * np.diff(Z))
prof = {ft: solve(n0, a0) for ft, a0 in A0.items()}
for nm, D, mh in (("J1351+0039", 3.6, 4.89e5), ("M51 cloud S", 8.0, 3.98e6), ("M51 cloud N", 8.0, 3.39e6)):
    print(f"\n{nm}: hydrogen {mh:.3g} Msun at {D} Mpc    true centre column / patch width kpc (arcsec) / line width / all-gas column at 20 kpc")
    for u in ("HM01", "FG09", "HM12"):
        for ft in A0:
            r, Y, M = prof[ft]; cl = [Cloud(r, Y[:, k], eta[u]) for k in range(len(n0))]; hm = np.log([c.M for c in cl]); g = lambda v: float(np.exp(np.interp(math.log(mh), hm, np.log(v)))); nn = g(n0); k = int(np.argmin(abs(n0 - nn))); fw = g([max(c.fw, 1e-3) for c in cl]); print(f"   {u} law {ft:9s}: {g([c.N0 for c in cl]):.2e} / {fw:.2f} ({fw / D / 1e3 * 206265:.0f}) / {g([c.W for c in cl]):.1f} / {cols(r, Y[:, k], 20):.2g}"); R[f"{nm} {u} {ft}"] = (g([c.N0 for c in cl]), fw)
        for c_ in (3.8, 9., 13., 19.):
            m, q, r, y = halo_at(c_, mh, u, 1.); print(f"   {u} halo c {c_:4.1f}     : {q.N0:.2e} / {q.fw:.2f} ({q.fw / D / 1e3 * 206265:.0f}) / {q.W:.1f} / {cols(r, y, 20):.2g}   ({m:.3g} Msun)"); R[f"{nm} {u} c{c_}"] = (q.N0, q.fw)
json.dump(R, open(os.path.join(L, "rlh1_tell_apart.json"), "w"), indent=1, default=float)
