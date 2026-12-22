"""CLF3 addendum A1, items 2 and 3: the term's own rotation curves. python3 -B clf3_curves.py <theta>. Measured baryons, halo ended right at the last point; outside it the clock has no charge. Held: (x^2 H_u)' = x^2 baryons + x^2 S W, S' = -u.
A galaxy fails if the pull is more than 0.1 dex below the law's at 3 or more measured points."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
from clf3_term import *
th = float(sys.argv[1]); D = os.path.join(REPO, "real_research", "data"); KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); MU = (2, 4, 6.3, 10, 16, 25, 40); T = {}; G = []; L = []; N = 400
def P(s): L.append(s); print(s, flush=True)
for line in open(D + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; T[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Q=v[16])
    except ValueError: pass
for n, q in T.items():
    f = f"{D}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, comments="#", ndmin=2); a = a[a[:, 1] > 0]; b = a[:, 3] * np.abs(a[:, 3]) + 0.5 * a[:, 4] ** 2 + 0.7 * a[:, 5] ** 2; G.append((n, (0.5 * q["L"] + 1.33 * q["HI"]) * 1e9, a[:, 0], np.maximum(b, 1e-2) * 1e6))
M = np.array([g[1] for g in G]); Rl = np.array([g[2][-1] for g in G]); k3 = np.sort(Rl / (52.7 * (M / 1e10) ** (1 / 3))); nmax = int(0.05 * len(G)); kmin = k3[len(G) - 1 - nmax]
P(f"theta {th:g}: {len(G)} galaxies. Last point over rule 6's edge: median {np.median(k3):.2f}, 84 per cent {np.percentile(k3,84):.2f}, largest {k3[-1]:.2f}. k_min (at most 5 per cent, {nmax} galaxies, beyond) = {kmin:.3f}")
rf = np.array([np.geomspace(g[2][0], g[2][-1], N) for g in G]); vb = np.array([np.interp(rf[i], g[2], g[3]) for i, g in enumerate(G)])                                        # galaxy, fine radius
lnA, x, S, u, Ph, xc, Q, Sc = family(th); F = Ph / x[:, None] ** 2; xi = x[::-1]
def held(n, s):
    """pull of a held clock from H_u(u, s) = n"""
    a = u1of(s, th); X = a * a / (1 + a); J1 = Jp(a); lo = 0.5 * ((n - th) + np.sqrt((n - th) ** 2 + 4 * n)); b = (n - th * J1) / (1 - th); mid = np.where(b > 0, law(np.maximum(b, 0)), 0); v = np.where(n >= J1, law(n), np.where(mid >= X, mid, lo)); return v, np.clip((a - np.maximum(v, X)) / (a - X), 0, 1)
v = np.geomspace(1e-4, 5, 300); w = max(float(np.max(np.abs(held(v - flux(v, s, th), s)[0] / v - 1))) for s in (1e-3, 0.03, 0.3, 1.0)); P(("PASS " if w < 1e-8 else "FAIL ") + f"the held pull inverts H_u ({w:.1e})")
for f, a0 in A0.items():
    if len(sys.argv) > 2 and f != sys.argv[2]: continue
    for mu in MU:
        k = mu / 1e3; X = rf * k; n = vb / (rf * KPC) / a0; XR = X[:, -1]; j = np.clip(np.searchsorted(-x, -XR), 1, len(x) - 1); w = ((x[j - 1] - XR) / (x[j - 1] - x[j]))[:, None]; at = lambda Z: np.exp((1 - w) * np.log(Z[j - 1]) + w * np.log(Z[j]))
        with np.errstate(all="ignore"): SA, uA, FA = at(S), at(u), at(F); HA = uA - FA
        rows = [(np.log(HA[i][g]), np.log(SA[i][g])) for i in range(len(G)) for g in [np.isfinite(HA[i]) & (HA[i] > 0)]]
        def inward(CR):
            """from the last point to the first: S' = -u, C' = x^2 S W (stiffness mass); returns the mass left over at the first point, which must be zero"""
            C = CR.copy(); s = np.array([np.exp(np.interp(np.log(n[i, -1] + C[i] / XR[i] ** 2), *rows[i])) for i in range(len(G))]); U = np.empty_like(n)
            for i in range(N - 1, 0, -1):
                a, b = X[:, i], X[:, i - 1]; dx = a - b; v0, w0 = held(np.maximum(n[:, i] + C / a ** 2, 1e-9), s); U[:, i] = v0; c = 0.5 * (a + b); sm, Cm = s + dx / 2 * v0, C - dx / 2 * a * a * s * w0; v1, w1 = held(np.maximum(0.5 * (n[:, i] + n[:, i - 1]) + Cm / c ** 2, 1e-9), sm); s, C = s + dx * v1, C - dx * c * c * sm * w1
            v0, w0 = held(np.maximum(n[:, 0] + C / X[:, 0] ** 2, 1e-9), s); U[:, 0] = v0; return C - X[:, 0] ** 3 * s * w0 / 3, U
        lo = np.zeros(len(G)); m0, U = inward(lo); hi = np.maximum(-2 * m0, 1e-14); ok = np.zeros(len(G), bool)
        for _ in range(30):
            ok = inward(hi)[0] >= 0
            if ok.all(): break
            hi = np.where(ok, hi, hi * 2)
        for _ in range(36): c = 0.5 * (lo + hi); p = inward(c)[0] >= 0; hi = np.where(p, c, hi); lo = np.where(p, lo, c)
        m0, U = inward(hi); it = int((~ok).sum()); d = float(np.max((np.abs(m0) / np.maximum(hi, 1e-14))[ok])); U[~ok] = 1e-9                                  # no static clock at all counts as a failure
        bad = []; pts = lost = inner = 0
        for i, g in enumerate(G): e = np.interp(g[2], rf[i], np.log10(law(n[i]) / U[i])) > 0.1; bad.append(e.sum() >= 3); pts += len(e); lost += e.sum(); inner += bad[-1] and e[: len(e) // 2].sum() >= e[len(e) // 2:].sum()
        bad = np.array(bad); lm = np.log10(M); P(f"  {f:9s} mu {mu:4g}: (c) {int(bad.sum()):3d} galaxies fail ({100*bad.mean():4.1f} per cent) {'PASS' if bad.mean() <= 0.05 else 'FAIL'}; {100*lost/pts:4.1f} per cent of points; {int(inner)} of them mainly in the inner half; below 1e9.5 Msun {int(bad[lm<9.5].sum())} of {int((lm<9.5).sum())}, above {int(bad[lm>=9.5].sum())} of {int((lm>=9.5).sum())} [no static solution {it}; left over at the centre {d:.0e}]")
open(f"{HERE}/clf3_curves_{th:g}{"_" + sys.argv[2] if len(sys.argv) > 2 else ""}.out", "w").write("\n".join(L) + "\n")
