"""JLY1, after the fact, no vote: question 4 with the share given way at each radius instead of one mean. The charge keeps, at every radius, the shape it had when it last met moving streams: relaxed place = round place + f(r) x the fluid's displacement.
  python3 -W ignore -B jly1_byradius.py [workers] -> jly1_byradius.out / .json.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; NWB = int(sys.argv[1]) if len(sys.argv) > 1 else 6; sys.argv = [sys.argv[0]]; from jly1_milky import *; import jly1_lib as LB; import jly1_clock as CK; LOG.clear(); OK.clear()
EDGE = np.array([3., 4., 5.5, 7., 10., 14., 20., 30., 45., 70., 110.]); MIDR = np.sqrt(EDGE[1:] * EDGE[:-1])
def shares(f):
    """mean over the four histories of the share given way, by the radius where the charge ends; and each history by itself"""
    o = []
    for k in range(4): d = dict(np.load(os.path.join(CK.OUTC, "%s_%d.npz" % (f, k)))); q = [CK.give_way(d, a, b)["f"] if ((d["R"][-1] > a) & (d["R"][-1] < b) & (np.hypot(d["v"][-1], d["vt"][-1]) < CK.SLOWEST)).sum() > 3 else np.nan for a, b in zip(EDGE[:-1], EDGE[1:])]; o.append(q)
    return np.array(o)
def fill(q): ok = np.isfinite(q); return lambda r: np.interp(np.log(r), np.log(MIDR[ok]), q[ok])
def by_radius(J, al, F):
    """first order; the strain counts from the place already given way to"""
    r = J.r; n = len(r); rm = np.sqrt(r[1:] * r[:-1]); dr = np.diff(r); fl = Jelly.__new__(Jelly); fl.__dict__.update(J.__dict__); fl.a, fl.b, fl.dr = {}, {}, {}; fl.answer(FLUID, True); f1, f2 = F(rm), F(r); vm = rm ** 2 * dr; wn = np.zeros(n); wn[1:] += dr / 2; wn[:-1] += dr / 2; vn = r ** 2 * wn
    Dm = sp.diags([-1 / dr, 1 / dr], [0, 1], shape=(n - 1, n)).tocsr(); Am = sp.diags([np.full(n - 1, .5)] * 2, [0, 1], shape=(n - 1, n)).tocsr(); ga = sp.diags(1 / rm); gb = Dm - ga @ Am; mid = lambda q: np.sqrt(q[1:] * q[:-1]); xm = mid(J.x); DD = Dm.T @ sp.diags(vm) @ Dm; Dy = Dm.T @ sp.diags(vm * J.along(xm)) @ Dm; Ca = sp.diags(vm * mid(J.rc)) @ Dm; o = {}
    for l in range(2, J.lmax + 1, 2):
        L, M = l * (l + 1), (l - 1) * (l + 2); K = sp.diags(vm * al * mid(J.W) * L); Cb = sp.diags(vn * L * J.rc / r); bc = np.zeros(n); bc[-1] = (l + 1) * r[-1]; bc[0] += l * r[0]; t = vn * L / r ** 2 + bc; Ks = sp.bmat([[ga.T @ K @ ga, ga.T @ K @ gb], [gb.T @ K @ ga, gb.T @ K @ gb + sp.diags(vn * al * J.W * L * M / r ** 2)]], format="csr"); C = sp.bmat([[Ca, Ca], [Cb, Cb]]); B = sp.block_diag([(DD + sp.diags(t)) / C4, -(Dy + sp.diags(t * J.across(J.x))) / C4]); Kt = sp.bmat([[Ks, C], [C.T, B]], format="csc")
        rhs = -np.r_[Ca @ J.pb[l], Cb @ J.pb[l], np.zeros(2 * n)]; rhs[:2 * n - 1] += Ks @ np.r_[f1 * fl.a[l], f2 * fl.b[l]]; sc = 1 / np.sqrt(np.abs(Kt).max(1).toarray().ravel()); S = sp.diags(sc); u = sc * splu((S @ Kt @ S).tocsc()).solve(sc * rhs); o[l] = u[2 * n - 1:3 * n - 1]
    J.out = o; return J
_p3 = pred
def pred(kind, foot, p, q=None, eps=.003):
    if not (isinstance(kind, tuple) and kind[0] == "radius"): return _p3(kind, foot, p, q, eps)
    return newton(p) + cold_at(by_radius(jelly(p, foot, eps), kind[1], fill(np.array(kind[2]))))
globals_ = fit.__globals__; globals_["pred"] = pred
def jobr(a): k, f, tag = a; return tag, k, f, fit(k, f)
if __name__ == "__main__":
    comps(); P("JLY1, after the fact, no vote: question 4 with the share given way by radius\n  kpc        " + " ".join("%6.1f" % x for x in MIDR)); S_ = {}
    for f in FT:
        S_[f] = shares(f); m = np.nanmean(S_[f], 0); P("  %-10s " % f + " ".join("%6.2f" % x for x in m))
        for k in range(4): P("     run %d   " % k + " ".join("%6.2f" % x for x in S_[f][k]))
    cen = PRI[0]; a, b, c = (cold_at(by_radius(jelly(cen, "canonical"), 1., lambda r: 0 * r + x)) for x in (0., 1., .27)); d, e, g = (cold_at(jelly(cen, "canonical").solve(1., x)) for x in (0., 1., .27)); check("no share gives the jelly, the whole share the fluid, one share the mean of the two", max(abs(a - d).max(), abs(b - e).max(), abs(c - g).max()) / abs(d).max() < 2e-3, "largest differences %.1e, %.1e, %.1e" % tuple(abs(x - y).max() / abs(d).max() for x, y in ((a, d), (b, e), (c, g))))
    J_ = [(("jelly", 1., 0.), f, "nothing given way") for f in FT] + [(("radius", al, tuple(np.nanmean(S_[f], 0))), f, "by radius, stiffness %g" % al) for al in (1., 3., .3) for f in FT] + [(("radius", 1., tuple(S_[f][k])), f, "by radius, run %d alone" % k) for f in FT for k in range(4)]
    with ProcessPoolExecutor(NWB) as ex: R = list(ex.map(jobr, J_))
    for tag, k, f, o in R: P("  %-9s %-28s %s" % (f, tag, line(o)))
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("JLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(HERE, "jly1_byradius.out"), "w").write("\n".join(LOG) + "\n"); json.dump([[t, f, o["word"], float(o["chi2"])] for t, k, f, o in R], open(os.path.join(HERE, "jly1_byradius.json"), "w"))
