"""SCM1, amendment A1: the count of scm1.py with the Milky Way's mass at 100 to 273 kpc as four more numbers (lane PLT1's 18 published values, unchanged). No vote.
  python3 -W ignore -B scm1_outer.py run NPROC | grade
Halos, settings, free numbers and references are scm1.py's. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import scm1 as S, numpy as np; K = S.K
PL = json.load(open(S.REPO + "/closure_2026_11_12/PLT1_outer_mass_vs_literature/plt1_results.json"))["rows"]
OUTR = [(c, float(r["r"]), math.log(r["M"]), (r["lo"] + r["hi"]) / 2 / r["M"], r["label"]) for c in "HS" for r in PL[c]]; RO = np.array(sorted({r[1] for r in OUTR})); RR = np.r_[S.RAD, RO]
GRP = [(c, far) for c in "HS" for far in (0, 1)]                                          # each class at 100 kpc (up to 149) and beyond (150 to 273)
Mb = np.r_[S.B["census"][:13], np.full(len(RO), S.B["census"][13])]                       # no more ordinary matter beyond 80 kpc on record (RAW1's profile is flat there)
def data(sel=lambda r: True, common=.2):
    """17 numbers: ln of 1e11 Msun, covariance with c and t in, weights that average the prediction over the rows of a group"""
    D, s = S.MAIN; n = 13; C = np.zeros((17, 17)); r0 = S.RAD; C[:13, :13] = np.outer(s, s) * np.exp(-abs(np.log(r0[:, None] / r0[None])) / math.log(2)); d = np.r_[D, np.zeros(4)]; W = np.zeros((17, len(RR))); W[:13, :13] = np.eye(13); use = list(range(13)); f = np.r_[np.maximum(np.log(r0 / 30) / math.log(80 / 30), 0), np.ones(4)]
    for i, (c, far) in enumerate(GRP):
        g = [r for r in OUTR if r[0] == c and (r[1] >= 150) == bool(far) and sel(r)]
        if not g: continue
        use.append(13 + i); v = np.array([r[2] for r in g]); e = np.array([r[3] for r in g]); d[13 + i] = v.mean(); C[13 + i, 13 + i] = ((v.var(ddof=1) if len(g) > 1 else 0.) + (e ** 2).mean()) / len(g)
        for r in g: W[13 + i, 13 + int(np.flatnonzero(RO == r[1])[0])] += 1 / len(g)
    for a in range(4):
        for b in range(4):
            if GRP[a][0] == GRP[b][0]: C[13 + a, 13 + b] += common ** 2
    u = np.array(use); V = C[np.ix_(u, u)] + .1 ** 2 + .15 ** 2 * np.outer(f[u], f[u]); return dict(D=d[u], V=np.linalg.inv(V), W=W[u], raw=C)
SETS = {"main": data(), "20 to 80 kpc only (the frozen count)": data(lambda r: False), "common error 0.3": data(common=.3), "halo stars only": data(lambda r: r[0] == "H"), "satellites and clusters only": data(lambda r: r[0] == "S"), "100 kpc only": data(lambda r: r[1] < 150), "beyond 150 kpc only": data(lambda r: r[1] >= 150), "without the two highest rows": data(lambda r: r[4] not in ("Li25", "Fritz20"))}
def chi(q, lnM): d = q["D"] - lnM @ q["W"].T; return np.einsum("...i,ij,...j->...", d, q["V"], d)
def law(foot, y): b = Mb * math.exp(y); return np.log(b * S.law(RR / np.array([S.rM(m, foot) for m in b])) / 1e11)
def job(a):
    foot, mu, th, y = a; M = S.M80 * math.exp(y); r = S.rM(M, foot); m = mu / 1e3 * r; lx = np.log(RR / r); P, I = [], []
    for fr in S.FR:
        for w in S.W0S:
            K._buf[:, 0] = 0; e = K.ends(w, m, th, fr); n = int(np.count_nonzero(K._buf[:, 0])); e = e[e[:, 0] <= 150.]; lr, Mr = np.log(K._buf[:n, 0]), K._buf[:n, 1].copy()
            for x in e: P.append(np.where(lx < math.log(x[1]), np.minimum(np.interp(lx, lr, Mr), 1 + x[0]), 1 + x[0])); I.append((x[0], x[1] * r, x[2] * r, x[3] * r if x[3] > 0 else -1, w, fr))
    if not I: return (foot, mu, th), {}
    L = np.log(np.array(P) * M / 1e11) + law(foot, y) - np.log(M * S.law(RR / r) / 1e11); out = {}
    for k, q in SETS.items(): c = chi(q, L) + (y / .1) ** 2; i = int(c.argmin()); out[k] = dict(chi2=float(c[i]), y=y, halo=list(map(float, I[i])), lnM=L[i].tolist())
    return (foot, mu, th), out
def plain(foot, q):
    from scipy.optimize import minimize, minimize_scalar
    a = minimize_scalar(lambda y: float(chi(q, law(foot, y)) + (y / .1) ** 2), bounds=(-.4, .4), method="bounded"); nf = lambda x: np.log1p(x) - x / (1 + x); H = 67.4 / S.KPC; rc = 3 * H ** 2 / 8 / math.pi / 6.6743e-11 * S.KPC ** 3 / 1.98892e30
    def g(p): y, lm, lc = p; M = 10 ** lm; c = math.exp(min(lc, 5)); R2 = (3 * M / 800 / math.pi / rc) ** (1 / 3); return float(chi(q, np.log((Mb * math.exp(y) + M * nf(RR * c / R2) / nf(c)) / 1e11)) + (y / .1) ** 2)
    h = min((minimize(g, (0., lm, lc), method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-6)) for lm in (11.7, 12.1) for lc in (2., 3.)), key=lambda z: z.fun); return float(a.fun), float(h.fun), float(a.x)
if __name__ == "__main__":
    f = S.BIG + "/best_outer.json"
    if sys.argv[1] == "run":
        from multiprocessing import Pool
        [K.outside(t) for t in S.TH]; todo = [(k, m, t, float(y)) for m in (6.3, 8., 10., 7., 5., 3.5, 16.) for t in S.TH for k in S.A0 for y in np.arange(-.28, .281, .04)]; best = {}
        with Pool(int(sys.argv[2])) as p:
            for i, (key, o) in enumerate(p.imap_unordered(job, todo, chunksize=2)):
                q = best.setdefault("%s|%g|%g" % key, {})
                for k, v in o.items():
                    if k not in q or v["chi2"] < q[k]["chi2"]: q[k] = v
                if i % 100 == 0: print("%d/%d %s" % (i, len(todo), time.strftime("%H:%M:%S")), flush=True)
        json.dump(best, open(f, "w")); sys.exit()
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); best = json.load(open(f)); O = {}; q = SETS["main"]
    P("SCM1 A1: the Milky Way's mass from 20 to 273 kpc. S2 per setting; columns " + " ".join("%g" % m for m in S.MU) + " per Mpc"); C = q["raw"]
    P("the four outer numbers, 1e11 Msun (error in ln without the shared 0.2): " + "; ".join("%s %s %.1f (%.2f)" % ({"H": "halo stars", "S": "satellites and clusters"}[c], "beyond 150 kpc" if far else "at 100 kpc", math.exp(q["D"][13 + i]), math.sqrt(C[13 + i, 13 + i] - .04)) for i, (c, far) in enumerate(GRP)))
    for foot in S.A0:
        P("\n== %s" % foot)
        for k, q in SETS.items():
            a, h, ya = plain(foot, q); c = {(m, t): best["%s|%g|%g" % (foot, m, t)][k]["chi2"] for m in S.MU for t in S.TH}; z = min(a, h, min(c.values())); s = {x: math.sqrt(max(v - z, 0)) for x, v in c.items()}; v = min((s[m, t], m, t) for m in S.VOTE for t in S.TH)
            if k == "main":
                O[foot] = dict(S={"%g|%g" % x: y for x, y in s.items()}, least=v[0], law=a, ordinary=h, reference=z); P("  chi-square for 17 numbers: law without an edge %.1f, ordinary halo %.1f, reference %.1f; S2:" % (a, h, z)); [P(x) for x in S.table(s)]
                b = best["%s|%g|%g" % (foot, v[1], v[2])][k]; u = b["halo"]; P("  kindest: %g per Mpc, theta %g: X %.1f, core to %.0f kpc, shell %s, end %.0f kpc; ordinary matter times %.2f" % (v[1], v[2], u[0], u[2], "from %.0f kpc" % u[3] if u[3] > 0 else "none", u[1], math.exp(b["y"]))); P("    r     " + " ".join("%5.0f" % x for x in RR)); P("    clock " + " ".join("%5.2f" % x for x in np.exp(b["lnM"]))); P("    data  " + " ".join("%5.2f" % x for x in np.exp(q["D"][:13])) + "   the four: " + " ".join("%.1f against %.1f;" % (math.exp(x), math.exp(y)) for x, y in zip(np.array(b["lnM"]) @ q["W"].T[:, 13:], q["D"][13:])))
            else: P("  %-40s least S2 %.2f at %g per Mpc, theta %g; per stiffness %s (law without an edge %.1f, reference %.1f)" % (k, *v, " ".join("%.1f" % min(s[m, t] for t in S.TH) for m in S.MU), a, z))
    json.dump(O, open(HERE + "/scm1_outer.json", "w"), indent=1); P("SCM1 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/scm1_outer.out", "w").write("\n".join(LG) + "\n")
