"""JLY1B: question 1. MWF1's fit with the jelly's field solved anew at every step (no table for the cold part), rows, squeeze."""
from jelly import *
from multiprocessing import Pool
import io, contextlib
CEN, SIG, KERR, KOBS, FOOT = F.CEN, F.SIG, F.KERR, F.KOBS, F.FOOT
def ch(i, c, s): a, b = CEN.copy(), SIG.copy(); a[i], b[i] = c, s; return dict(cen=a, sig=b)
M230 = dict(vo=np.array([230.8, 211.3, 182.8]), ve=np.array([3.2, 3.9, 13.7]))
ROWS = [("alpha 1 (votes)", 1., {}), ("alpha 0.3", .3, {}), ("alpha 3", 3., {}), ("no movement", None, {}), ("alpha 0.0001", 1e-4, {}),
        ("disc length 2.64+-0.13", 1., ch(0, 2.64, .13)), ("column +-2.1", 1., ch(1, 33.1, 2.1)), ("bulge 1.56+-0.3", 1., ch(2, 1.56e10, .3e10)), ("bulge 0.70+-0.1", 1., ch(2, .7e10, .1e10)),
        ("5% each, quadrature", 1., dict(kerr=np.hypot(KERR, .05 * KOBS))), ("5% each, straight sum", 1., dict(kerr=KERR + .05 * KOBS)), ("Monari 230.8+-3.2", 1., M230), ("eps 0", 1., dict(eps=0.)),
        ("5% shared by all pulls", 1., "shared"), ("ordinary matter alone", "bare", {})]
def sun(k): o = np.argsort(RK); return np.interp(R0, RK[o], k[o])
def shared(f):
    """one factor (1 + 0.05 q) on all predicted pulls, q +- 1"""
    from scipy.optimize import least_squares
    sc = np.array([1, 10, 1e10, .3, 1.]); st = {}
    def parts(q):
        p = q * sc; v, k = predict(("jelly", 1.), p[:4], f); st["v"], st["k"] = v, k
        return [(v - F.VOBS) / F.VERR, (k / (1 + .05 * p[4]) - KOBS) / KERR, np.r_[(p[:4] - CEN) / SIG, p[4]]]
    r = least_squares(lambda q: np.concatenate(parts(q)), np.r_[2.0, 31, 1.5e10, .95, 0] / sc, xtol=1e-9, ftol=1e-9); o = parts(r.x); c = [float((x ** 2).sum()) for x in o]; t = sum(c); pv = F.C2.sf(t, 46)
    mx = max(np.abs(o[0]).max(), np.abs(o[2]).max()); w = "ONE MILKY WAY DOES IT" if pv >= .01 and mx <= 2 else "STRAINED" if pv >= .0027 and mx <= 3 else "FAILS"
    return dict(tot=t, c=c, p=(r.x * sc)[:4], v=st["v"], k=st["k"], pv=pv, word=w, ds=o[0], dp=o[2], res=o)
def job(a):
    (nm, al, kw), f = a
    if kw == "shared": r = shared(f)
    else: r = F.fit("bare" if al == "bare" else ("jelly", al), f, **kw)
    b = io.StringIO()
    with contextlib.redirect_stdout(b): F.show(f"{nm}, {f}", r)
    lab = ["V Sun", "V 20", "V 50", "disc length", "column", "bulge", "gas", "shared"]; x = np.r_[r["ds"], r["dp"]]; i = np.abs(x).argmax()
    return nm, f, b.getvalue().rstrip() + "; worst %s %+.2f; largest single pull miss %.2f; pull at Sun %.1f" % (lab[i], x[i], np.abs(r["res"][1]).max(), sun(r["k"])), r["p"]
def squeezes(p, f):
    r = np.geomspace(4, 20, 400); mu = np.sin(np.r_[0, np.geomspace(1e-3, np.pi / 2, 400)])
    for J, n in ((Jelly(60), "orders to 60"), (Jelly(120, (120, 800, 120)), "orders to 120, twice the shells")):
        J.solve(p, A0[f], EPS, 1.); q, b = J.squeeze(r, mu); i, j = np.unravel_index(np.abs(q).argmax(), q.shape); o = J.squeeze(np.array([R0]), np.array([0.]))[0][0, 0]
        i2, j2 = np.unravel_index(np.abs(b).argmax(), b.shape); ip = np.abs(q[:, 0]).argmax(); S = np.sqrt(q ** 2 / 2 + 2 * b ** 2)
        print(f, n, "largest |e11-e22| %.4f (signed %+.4f) at r %.2f kpc, latitude %.1f deg; in the plane largest %+.4f at %.2f kpc; at the Sun %+.4f; largest |e_n1| %.4f at r %.2f, latitude %.1f; largest S %.4f" % (abs(q[i, j]), q[i, j], r[i], np.degrees(np.arcsin(mu[j])), q[ip, 0], r[ip], o, np.abs(b).max(), r[i2], np.degrees(np.arcsin(mu[j2])), S.max()), flush=True)
    R = np.geomspace(1.5, 20, 800); e = np.abs(J.squeeze(R, np.array([0.]))[0][:, 0]); print("   in the plane |e11-e22| at 2, 3, 4, 5, 6, 10, 20 kpc:", np.interp([2, 3, 4, 5, 6, 10, 20], R, e).round(3), "; falls below 0.5 at %.2f kpc" % R[np.where(e > .5)[0].max()], flush=True)
if __name__ == "__main__":
    best = {}
    with Pool(5) as P5:
        for nm, f, t, p in P5.imap(job, [(r, f) for r in ROWS for f in FOOT], chunksize=1):
            print(t, flush=True)
            if nm.startswith("alpha"): best[nm, f] = p
    print("\n== squeeze at the best alpha 1 fits; 1 = north-south, 2 = round the axis")
    for f in FOOT: squeezes(best["alpha 1 (votes)", f], f)
    print("\n== finer grid and twice the orders at the best alpha 1 fits; ordinary matter solved afresh on MWF1B's halved grid")
    from field import Grid, rho_model
    J2 = Jelly(120, (120, 800, 120)); g = Grid(320, 300)
    for f in FOOT:
        p = best["alpha 1 (votes)", f]; v, k = predict(("jelly", 1.), p, f); v2, k2 = predict(("jelly", 1.), p, f, J=J2); print(f, "cold part finer: V %.4f pull %.4f" % (np.abs(v - v2).max(), np.abs(k - k2).max()))
        J2.solve(p, A0[f]); mc = g.mass(rho_model(*p)); a, b = g.read(g.solve(mc)); v3 = np.sqrt(a + J2.cold(RV, 0.)[0] * RV); k3 = (b + J2.cold(RK, ZK)[1]) / KU
        print(f, "all afresh: V", v3.round(2), "largest change V %.3f pull %.3f; chi-square %.2f; ordinary mass %.3g" % (np.abs(v - v3).max(), np.abs(k - k3).max(), (((v3 - F.VOBS) / F.VERR) ** 2).sum() + (((k3 - KOBS) / KERR) ** 2).sum() + (((p - CEN) / SIG) ** 2).sum(), 2 * mc.sum()), flush=True)
