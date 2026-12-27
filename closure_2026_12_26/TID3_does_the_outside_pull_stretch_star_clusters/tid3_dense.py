"""TID3, after the reading (no vote): the made-up clusters take the pull inside to be weak against the Galaxy's outside pull. In dense hearts it is not so weak. Here MOND's second field theory (QUMOND) is solved in full for a round ball of stars (Plummer) in the outside pull, by multipoles, and the stretch of the heart's equal-potential surface is compared with the weak-pull answer. Then the reading is repeated with what MOND asks scaled down in each cluster accordingly.
python3 -B -W ignore tid3_dense.py -> tid3_dense.out, tid3_dense.json"""
import sys; from tid3_read import *
from numpy.polynomial.legendre import leggauss, Legendre
def nu(y): return .5 + np.sqrt(.25 + 1 / y)
def heart(own, a0=1., x=2.09, nr=700, nt=48, lmax=9):
    """own: Newton's pull of the ball at its half-mass radius over the whole outside pull x (in a0). -> stretch of the equal-potential surface that crosses the short axis at 0.5, 1 and 1.5 Plummer lengths. Everything in units of a0 and of the Plummer length."""
    y0 = x * x / (1 + x); rh = 1.3048; GM = own * x * rh ** 2 * 2.; r = np.geomspace(2e-3, 400, nr); u, w = leggauss(nt); R, U = np.meshgrid(r, u, indexing="ij"); S = np.sqrt(1 - U * U)        # u = cos of the angle from the outside pull
    gi = -GM * R / (R * R + 1) ** 1.5; gr, gt = gi + y0 * U, -y0 * S; y = np.hypot(gr, gt); f = nu(y); n0 = nu(y0); Fr, Ft = f * gr - n0 * y0 * U, f * gt + n0 * y0 * S        # F: MOND's pull source less that of the outside pull alone
    # div F = (1/r^2) d(r^2 Fr)/dr + (1/(r sin)) d(sin Ft)/dtheta ; by multipoles: s_l(r) = int P_l div F, the angle part done by parts
    P = [Legendre.basis(l) for l in range(lmax)]; dP = [p.deriv() for p in P]; Phi = np.zeros_like(R)
    for l in range(lmax):
        c = (2 * l + 1) / 2; a = c * (Fr * P[l](U) * w).sum(1); b = c * (Ft * S * dP[l](U) * w).sum(1)        # int P_l (1/sin) d(sin Ft)/dtheta sin dtheta = -int Ft dP_l/dtheta sin dtheta = + int Ft S P_l'(u) du
        s = np.gradient(r * r * a, np.log(r)) / r ** 3 + b / r        # source of the potential: lap Phi_l = -div F
        q = -s; dl = np.gradient(np.log(r)); A = np.cumsum(q * r ** (l + 3) * dl); B = np.cumsum((q * r ** (2 - l) * dl)[::-1])[::-1]; Phi += (-(A * r ** (-l - 1) + B * r ** l) / (2 * l + 1))[:, None] * P[l](U)
    ax = np.zeros((2, nr)); perp = np.zeros(nr)        # potential along the line (both ways) and across it: from the nodes by a polynomial fit in u
    V = np.polynomial.legendre.legvander(u, lmax - 1); C = np.linalg.lstsq(V, Phi.T, rcond=None)[0]; ax[0] = C.T @ np.ones(lmax); ax[1] = C.T @ (-1.) ** np.arange(lmax); perp = C.T @ np.array([p(0.) for p in P]); al = .5 * (ax[0] + ax[1]); out = []
    for h in (.5, 1., 1.5): v = np.interp(h, r, perp); out.append(np.interp(v, al, r) / h)
    return out
if __name__ == "__main__":
    OUT, J = [], {}; say = lambda s: (print(s, flush=True), OUT.append(s)); x = 2.09; K0 = -1 / (2 * (x * x / (1 + x)) * (.25 + (1 + x) / x ** 2) ** .5) / (.5 + (.25 + (1 + x) / x ** 2) ** .5); say("weak-pull answer for a ball of stars: outside pull %.2f a0, K = %.3f, stretch of the far surfaces %.3f" % (x, K0, 1 / (1 + K0 / 2)))
    g = [.001, .01, .03, .06, .1, .15, .2, .3, .45, .7, 1., 1.5]; T_ = np.array([heart(o) for o in g]); say("own pull over the outside pull -> stretch of the surface at 0.5, 1, 1.5 Plummer lengths"); [say("   %.3f: %.4f %.4f %.4f" % (o, *t)) for o, t in zip(g, T_)]; red = (T_[:, 1] - 1) / (T_[0, 1] - 1); say("share of the weak-pull stretch that is left: " + ", ".join("%.3f: %.2f" % z for z in zip(g, red))); J["share"] = [g, red.tolist()]
    c, m = clusters(); H = radii(m); Rk = 1e3 * c.Rgal.values; T = lambda a: askedof(a, c, H); N1, N2 = T("base"), T("Mnb"); N = .5 * (N1 + N2); P, E = N + T("heavier") - N1, N + T("edge") - N1; n = rings(H, c); half = np.array([np.median(H[i]) for i in c.id]); own = 4.30091e-3 * .5 * c.M.values / np.maximum(half * c.RJ.values, .1) ** 2 / (OM_ ** 2 * R0_ ** 2 / Rk); f = np.interp(np.log(own), np.log(g), red)[:, None]; sc = {a: (stretch(A0S[a], Rk) / stretch(A0S[a], R0_))[:, None] * f for a in "ca"}; M = {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}; O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; k = np.isfinite(O[:, 0]) & np.all([np.isfinite(A[:, 0]) for A in (N, P, E, *M.values())], 0); lib = json.load(open(os.path.join(HERE3, "tid3_read.json")))["library"]
    say("own pull over the outside pull in the %d clusters: middle %.3f, 90 per cent below %.3f, 99 per cent below %.3f; share left: middle %.2f, lowest %.2f" % (k.sum(), *np.quantile(own[k], [.5, .9, .99]), np.median(f[k]), f[k].min()))
    for t in NAMES: r = total(fits(O, N, M[t], P, E, n, k), lib); J[t] = r; say("%-36s U %+.3f +- %.3f (K), %+.3f +- %.3f (B), %+.3f +- %.3f (heart alone); MOND asks 1, that is %.1f, %.1f, %.1f errors away" % (NAMES[t], *r["K"][:2], *r["B"][:2], *r["H"], *[(1 - r[q][0]) / r[q][1] for q in "KBH"]))
    open(os.path.join(HERE3, "tid3_dense.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_dense.json"), "w"), indent=1)
