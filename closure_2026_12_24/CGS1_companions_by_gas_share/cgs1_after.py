"""CGS1, after the word, not frozen: is the trend made by companions' hydrogen counted as the host's? Direct gauge: a blended companion drags the host's hydrogen redshift towards its own.
python3 -W ignore -B cgs1_after.py -> cgs1_after.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1 import *; LG = []; import cgs1; cgs1.LG = LG
def P(s=""): print(s, flush=True); LG.append(s)
s = Sky(beam=0.); H, Q, i = s.H, s.Q, s.i; opt = H["has"][i]; ang = Q["s"] / 60; cz = H["cz"][i]; N = neighbours()
t = cKDTree(N["u"]); u = xyz(H["ra"], H["dec"]); d_, j_ = t.query(u, k=3); zo = np.full(len(u), np.nan)
for q in range(2, -1, -1): g = (d_[:, q] * 206265 < 5) & (abs(N["cz"][j_[:, q]] - H["cz"]) < 300); zo[g] = N["cz"][j_[:, q][g]]
off = (H["cz"] - zo)[i] / (1 + cz / C); BINS = ((.3, 1.), (1., 1.5), (1.5, 2.), (2., 2.5), (2.5, 3.), (3., 3.5), (3.5, 4.), (4., 5.), (5., 7.), (7., 12.), (12., 60.)); rg = np.random.default_rng(3)
P("how far the host's hydrogen redshift is dragged towards a companion, as a share of the speed between them (companions within 250 km/s, hosts with an optical redshift); 0 = nothing blended")
for a, b in BINS:
    k = opt & (ang >= a) & (ang < b) & (abs(s.dv) < 250) & (abs(off) < 150); y, x = off[k], s.dv[k]; f = lambda w: (w * x * y).sum() / (w * x * x).sum(); e = np.std([f(np.bincount(rg.integers(0, k.sum(), k.sum()), minlength=k.sum())) for _ in range(200)]); P("  %4.1f to %4.1f arcmin: %5d companions, share %+.3f +- %.3f" % (a, b, k.sum(), f(np.ones(k.sum())), e))
P("slope b by angle, all rings and 30 to 150 / 150 to 300 kpc alone")
def part(k):
    if k.sum() < 250: return "   (few)     "
    b = s.b(sub=k); u_, inv = np.unique(i[k], return_inverse=True); q = []
    for _ in range(60): w = np.zeros(len(i)); w[k] = np.bincount(rg.integers(0, len(u_), len(u_)), minlength=len(u_))[inv] + 1e-9; q.append(s.b(w=w, sub=k))
    return "%+.3f +- %.3f" % (b, np.std(q))
for a, b in ((.3, 1.5), (1.5, 3.), (3., 4.), (4., 6.), (6., 60.)): k = (ang >= a) & (ang < b); P("  %4.1f to %4.1f arcmin: %5d companions, b %s | %s | %s" % (a, b, k.sum(), part(k), part(k & (s.R < 150)), part(k & (s.R >= 150))))
P("what blending would do: law alone true, companions' hydrogen added whole to the host inside an aperture, within 250 km/s; companions beyond 3 arcmin counted"); z = Sky(); mc = np.where(np.isfinite(z.Q["lm"]), z.Q["lm"], z.H["ms"][z.i] - 1.2); gc = 10 ** (mc + MID(np.clip(mc + .3, 8.5, 11.5))); sg = 10 ** logsig(z.H, z.Q, "law", z.K)
for ap in (0., 3.5, 4., 5., 6.):
    o = []
    for _ in range(40):
        S = sg * 10 ** (.10 * rg.normal(size=len(z.u)))[z.inv]; n = len(S); v = np.where(rg.random(n) < .17, rg.uniform(-1000, 1000, n), rg.normal(size=n) * np.sqrt(S * S + 625)); v = np.clip(v, -999, 999); add = np.bincount(z.inv, np.where((abs(v) < 250) & (z.Q["s"] < ap * 60), gc, 0)); H2 = {k: q.copy() for k, q in z.H.items() if k in ("ms", "mg", "mb", "x")}; H2["mg"][z.u] = L10(10 ** H2["mg"][z.u] + add); H2["mb"] = L10(10 ** H2["ms"] + 10 ** H2["mg"]); H2["x"] = share(H2["ms"], H2["mg"]); x = H2["x"][z.i]; m = np.digitize(H2["mb"][z.i], MB); X = np.c_[np.eye(m.max() + 1)[m][:, np.unique(m)], x]; o.append(fitx(v, z.s0, X, cells(H2, z.Q), 1000.)[-1] + lsq(L10(z.s0), x, H2["mb"][z.i]))
    P("  aperture %.1f arcmin: b %+.3f +- %.3f" % (ap, np.mean(o), np.std(o) / 40 ** .5))
P(END); open(os.path.join(OUT, "cgs1_after.out"), "w").write("\n".join(LG) + "\n")
