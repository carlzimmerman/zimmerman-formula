from fit import *
import fit as F
from scipy.optimize import minimize_scalar
def tilt(r): pass
if __name__ == "__main__":
    V230 = np.array([230.8, 211.3, 182.8]); E230 = np.array([3.2, 3.9, 13.7])
    def ch(i, c, s):
        a, b = CEN.copy(), SIG.copy(); a[i], b[i] = c, s; return dict(cen=a, sig=b)
    rows = {"MAIN": {}, "disc length 2.64+-0.13": ch(0, 2.64, .13), "column +-2.1": ch(1, 33.1, 2.1), "bulge 1.56+-0.3": ch(2, 1.56e10, .3e10),
            "bulge 0.70+-0.1": ch(2, .7e10, .1e10), "5% quadrature": dict(kerr=np.hypot(KERR, .05 * KOBS)), "5% straight sum": dict(kerr=KERR + .05 * KOBS),
            "Monari 230.8+-3.2": dict(vo=V230, ve=E230), "eps 0": dict(eps=0.)}
    main = {}
    for k, kw in rows.items():
        pr("\n==", k); H = fit("halo", **{a: b for a, b in kw.items() if a != "eps"}); show("halo", H)
        for f in FOOT:
            for m in ("exact", "round"):
                r = fit(m, f, **kw); show(m + " " + f, r, H)
                if k == "MAIN": main[m, f] = r
        if k == "MAIN": main["halo"] = H; show("ordinary matter alone", fit("bare"))
    pr("\n== direct solve at each best fit")
    g = Grid(); g2 = Grid(320, 300)
    for f in FOOT:
        r = main["exact", f]
        for n, gg in (("base", g), ("half step", g2)):
            v2, kz = gg.read(gg.solve(gg.mass(rho_model(*r["p"])), A0[f])); v, k = np.sqrt(v2), kz / KU
            pr(f, n, "V", v.round(2), "table off: speed %.5f pull %.5f" % (np.abs(r["v"] / v - 1).max(), np.abs(r["k"] / k - 1).max()),
               "chi2 direct %.2f" % (((v - VOBS) ** 2 / VERR ** 2).sum() + ((k - KOBS) ** 2 / KERR ** 2).sum() + r["c"][2]))
        ks = g.read(g.solve(g.mass(rho_model(*r["p"])), A0[f]), RKq=np.array([R0]))[1] / KU
        pr(f, "pull at the Sun", ks.round(1), "(66.4 +- 2.2); mass of ordinary matter %.3g" % (2 * g.mass(rho_model(*r["p"])).sum()))
        o = np.argsort(RK); q = r["res"][1][o]; pr("  pull misfit in errors, mean by R thirds", [round(float(x.mean()), 2) for x in np.array_split(q, 3)])
    pr("\n== mix: share w exact, 1 - w round")
    for f in FOOT:
        for w in (0, .25, .5, .75, 1.): show(f"{f} w={w}", fit("exact", f, w=w), main["halo"])
    pr("\n== known answer 2: 43 pulls only, column 33.06, gas 1, eps 0, best disc length")
    for f in FOOT:
        for b in (.70e10, 1.56e10):
            c = lambda rd: (((predict("exact", np.array([rd, 33.06, b, 1.]), f, 0.)[1] - KOBS) / KERR) ** 2).sum()
            m = minimize_scalar(c, bounds=(1.4, 4.2), method="bounded"); pr(f, b, "chi2 %.1f at Rd %.2f" % (m.fun, m.x))
    pr("\n== pulls alone / speeds alone, priors kept (where the strain sits)")
    for f in FOOT:
        show(f + " no speeds", fit("exact", f, ve=VERR * 1e4)); show(f + " no pulls", fit("exact", f, kerr=KERR * 1e4))
    pr("\n== planted, 100 draws each")
    rng = np.random.default_rng(20261224)
    for src, f in ((("exact", "canonical"), "canonical"), (("exact", "alt"), "alt"), ("halo", "canonical"), ("halo", "alt")):
        t = main[src]; p0 = CEN if src != "halo" else None
        n = 0; lev = 0
        for _ in range(100):
            # truth at the best fit; data scattered by their errors, prior centres scattered round the truth
            r = fit("exact", f, vo=t["v"] + VERR * rng.normal(size=3), ko=t["k"] + KERR * rng.normal(size=43), cen=t["p"][:4] + SIG * rng.normal(size=4), starts=[tuple(t["p"][:4])])
            n += r["word"].startswith("ONE")
        pr("made with", src if src == "halo" else src[0], "read with exact", f, ": ONE MILKY WAY DOES IT", n, "of 100")
