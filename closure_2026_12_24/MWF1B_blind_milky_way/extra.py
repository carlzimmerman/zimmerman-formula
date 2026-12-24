"""after the main run: how near the words are to the page's edges, chi-square along the disc length, planted draws with fixed priors, bulge bound"""
from fit import *
from scipy.optimize import minimize
SC = np.array([1, 10, 1e10, .3])
def lim(f, n, model="exact", eps=EPS):
    def al(q): p = q * SC; v, k = predict(model, p, f, eps); return (v - VOBS) / VERR, (k - KOBS) / KERR, (p - CEN) / SIG
    con = {"type": "ineq", "fun": lambda q: n - np.abs(np.r_[al(q)[0], al(q)[2]])}; best = None
    for s in ([2., 28, 1.6e10, .8], [1.9, 30, 1.4e10, .9], [2.3, 28, 1.9e10, .75]):
        r = minimize(lambda q: sum((x ** 2).sum() for x in al(q)), np.array(s) / SC, constraints=con, method="SLSQP", options=dict(maxiter=300, ftol=1e-10))
        if r.success and (best is None or r.fun < best.fun): best = r
    if best is None: return "none found"
    o = al(best.x); return "chi2 %.1f (pulls %.1f) p %.2g pars %s off V %s priors %s" % (best.fun, (o[1] ** 2).sum(), C2.sf(best.fun, 46), (best.x * SC).round(2), o[0].round(2), o[2].round(2))
if __name__ == "__main__":
    np.seterr(all="ignore")
    g = Grid()
    for f in FOOT:
        for n in (2, 2.5, 3): pr(f, "held inside", n, "errors everywhere:", lim(f, n))
        r = fit("exact", f); pr(f, "best fit unrounded, off: V", r["ds"].round(3), "priors", r["dp"].round(3))
    pr("round canonical held inside 2:", lim("canonical", 2, "round"))
    pr("chi2 of 43 pulls (col 33.06, gas 1, eps 0) along the disc length")
    L = [2.0, 2.15, 2.3, 2.4, 2.5, 2.6, 2.64, 2.8, 3.0]; pr("Rd", L)
    for f in FOOT:
        for b in (.70e10, 1.56e10): pr(f, b, [round(float((((predict("exact", np.array([x, 33.06, b, 1.]), f, 0.)[1] - KOBS) / KERR) ** 2).sum()), 1) for x in L])
    b = 1.56e10; kz = g.read(g.solve(g.mass(rho_model(2.4, 33.06, .7e10, 1.)), A0["canonical"], 0.))[1] / KU; pr("  direct, canonical .70e10 Rd 2.4: %.1f" % (((kz - KOBS) / KERR) ** 2).sum())
    pr("disc-length row, bulge free past the table (direct solves, Nelder-Mead)")
    for f in FOOT:
        s = SIG.copy(); s[0] = .13; c = CEN.copy(); c[0] = 2.64; gg = Grid(110, 100)
        def fun(q):
            p = q * SC; v2, kz = gg.read(gg.solve(gg.mass(rho_model(*p)), A0[f]))
            return (((np.sqrt(v2) - VOBS) / VERR) ** 2).sum() + (((kz / KU - KOBS) / KERR) ** 2).sum() + (((p - c) / s) ** 2).sum()
        r = minimize(fun, np.array([2.2, 29, 2.75e10, .62]) / SC, method="Nelder-Mead", options=dict(maxfev=130, xatol=3e-3, fatol=.03)); pr(f, "chi2 %.1f p %.2g" % (r.fun, C2.sf(r.fun, 46)), r.x * SC, "priors off", ((r.x * SC - c) / s).round(2))
    rng = np.random.default_rng(7)
    for f in FOOT:
        for nm, t0 in (("best fit", fit("exact", f)["p"]), ("prior centres", CEN)):
            v0, k0 = predict("exact", t0, f); n = 0
            for _ in range(100): n += fit("exact", f, vo=v0 + VERR * rng.normal(size=3), ko=k0 + KERR * rng.normal(size=43), cen=t0, starts=[tuple(t0)])["word"].startswith("ONE")
            pr("planted at", nm, f, "prior centres at the truth, not scattered: ONE MILKY WAY DOES IT", n, "of 100")
