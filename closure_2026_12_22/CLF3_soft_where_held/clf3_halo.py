"""CLF3 step 1: health of the term and its halos. python3 -B clf3_halo.py <health|second|table> <theta>. Rules FROZEN_CRITERIA.md section 3 and 7. No data."""
import sys, os, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from clf3_term import *
mode, th = sys.argv[1], float(sys.argv[2]); L = []; bad = 0; SC = os.environ["CLF3_SCRATCH"]; os.makedirs(SC, exist_ok=True); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KM = 6.6743e-11 * 1.98892e30 / 3.0856776e19 ** 2; MU = (6.3, 10, 16, 25, 40)
def ck(ok, s):
    global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s); print(L[-1], flush=True)
def P(s): L.append(s); print(s, flush=True)
if mode == "health":
    import mpmath as mp; mp.mp.dps = 40; T = mp.mpf(str(th)); J = lambda u: u * u / 2 - u + mp.log(1 + u); Jm = lambda u: u * u / (1 + u); Tm = lambda a: a - mp.log(1 + a) - a * a / (2 * (1 + a) ** 2)
    def U1(S):
        c = S * S / 2 / T; lo, hi = mp.mpf(10) ** -12, mp.mpf(10) ** 6
        for _ in range(170): q = mp.sqrt(lo * hi); lo, hi = (q, hi) if Tm(q) < c else (lo, q)
        return mp.sqrt(lo * hi)
    def eta(u, a):
        if u >= a: return mp.mpf(0)
        X = a * a / (1 + a); g = lambda v: Jm(a) * (a - v) - (J(a) - J(v)); return T * (g(u) if u >= X else g(X) + (X - mp.log(1 + X)) - (u - mp.log(1 + u)))
    a = U1(mp.mpf("0.3")); q = max(abs(eta(mp.mpf(v), a) - mp.quad(lambda t: T * min(t / (1 + t), Jm(a) - Jm(t)), sorted({mp.mpf(v), max(mp.mpf(v), a * a / (1 + a)), a}))) for v in ("0", "0.01", "0.1", "0.3")); ck(q < 1e-20 and abs(eta(mp.mpf(0), a) - mp.mpf("0.045")) < 1e-20, f"the term is the integral of s, and eta(0, S) = S^2/2 (largest difference {float(q):.1e})")
    lo = [1, 1]; hi = [0, 0]; n = 0
    for S in np.geomspace(1e-4, 3, 28):
        a = U1(mp.mpf(float(S))); H = lambda u: J(u) - eta(u, a)
        for u in list(np.geomspace(1e-5, 30, 60)) + [float(a) * f for f in (0.2, 0.7, 0.98, 1.02)] + [float(a * a / (1 + a)) * f for f in (0.98, 1.02)]:
            u = mp.mpf(float(u)); d = u * mp.mpf("1e-6"); A = (H(u + d) - 2 * H(u) + H(u - d)) / d ** 2; B = (H(u + d) - H(u - d)) / (2 * d) / u; n += 1
            for i, v in enumerate((A, B)): lo[i] = min(lo[i], float(v)); hi[i] = max(hi[i], float(v))
    ok = min(lo) > 0 and max(hi) < 1; ck(ok, f"HEALTH theta {th}: {n} points, S 1e-4 to 3, u 1e-5 to 30. H_uu from {lo[0]:.3g} to 1 - {1-hi[0]:.3g}; H_u/u from {lo[1]:.3g} to 1 - {1-hi[1]:.3g}. KYN1's lines: both strictly between 0 and 1"); P("HEALTHY" if ok else "NOT HEALTHY")
    g = np.geomspace(1e-6, 20, 4000); w = max(float(np.max(np.abs(flux(uof(f, S, th)[0], S, th) / f - 1))) for S in (1e-3, 0.03, 0.3, 2) for f in [np.minimum(g, 0.95)]) if th < 1 else 0; ck(w < 1e-9, f"the pull from the flux inverts the flux from the pull ({w:.1e})")
if mode in ("table", "second"):
    fam = family(th); lnA, x, S, u, Ph, xc, Q, Sc = fam; ok = np.isfinite(xc); mg = np.exp(np.linspace(np.log(1e-9), np.log(20), 239)); H = np.array([halo(m, th, fam)[:6] for m in mg], float)
if mode == "table":
    k0 = outside(np.log([1e-8, 1e-6]), th, key=False); X, (s, v, p) = k0[0], k0[1]; i = np.searchsorted(-X, -np.array([5, 1, 0.3, 0.1])); lin = np.outer((1 + X[i]) * np.exp(-X[i]) / X[i] ** 2, [1e-8, 1e-6]); ck(np.max(np.abs(v[i] / lin - 1)) < 0.01, f"key off: CLF2's tail (1 + x) exp(-x)/x^2, largest difference {np.max(np.abs(v[i]/lin-1)):.1e}")
    j = int(np.argmin(np.abs(lnA - math.log(1e-3)))); sl = [-(np.log(S[b, j] * x[b]) - np.log(S[a, j] * x[a])) / (x[b] - x[a]) for a, b in ((np.searchsorted(-x, -q), np.searchsorted(-x, -q + 1)) for q in (28, 15, 5, 2))]; P(f"     far field: d ln(S x)/dx = {[round(float(q), 4) for q in sl]} at x = 27.5, 14.5, 4.5, 1.5 for A = 1e-3. Frozen control 2 said 1/sqrt(1 - theta) = {1/math.sqrt(1-th):.4f}; the term as frozen gives 1 (DEPARTURES.md D1)")
    ck(abs(sl[0] - 1) < 0.01, "control 2 as corrected in D1, before any result: the far field falls as exp(-mu r)/r")
    R0, u0, S0, q0, x0, _ = halo(1e-9, th, fam); P(f"     mu to 0: x_R {R0:.4f} at m 1e-9, against sqrt(m) {math.sqrt(1e-9):.1e}: the halo reaches {R0/math.sqrt(1e-9):.0f} r_M and grows without end as mu falls; inside it the pull is the law's by construction")
    f2 = family(th, h=0.5); d = max(abs(halo(m, th, f2)[0] / halo(m, th, fam)[0] - 1) for m in (1e-6, 1e-4, 1e-2, 0.1)); ck(d < 1e-3, f"half the step: edges move by at most {d:.1e}")
    xg = np.geomspace(2.5e-3, 29, 900); U = np.full((len(mg), len(xg)), np.nan)
    for n, m in enumerate(mg):
        R, uR, SR, q, X, _ = H[n]
        if R <= 0: continue
        a = np.interp(np.log(q), np.log(Q[ok]), lnA[ok]); j = min(max(np.searchsorted(lnA, a), 1), len(lnA) - 1); w = (a - lnA[j - 1]) / (lnA[j] - lnA[j - 1]); lu = (1 - w) * np.log(u[:, j - 1]) + w * np.log(u[:, j]); f = q / xg ** 2; U[n] = np.where(xg < R, law(m / xg ** 2), np.where(xg < X, f / np.maximum(1 - f, 1e-9), np.exp(np.interp(-xg, -x, lu))))
    np.savez(f"{SC}/halo_{th:g}.npz", lnm=np.log(mg), R=H[:, 0], uR=H[:, 1], SR=H[:, 2], q=H[:, 3], xc=H[:, 4], ins=H[:, 5], lnx=np.log(xg), lnu=np.log(U)); P(f"     m above which no halo keeps the law everywhere inside: {mg[H[:,0]>0].max():.2f} (KYN1's floor near a point body: 2 theta = {2*th:g}); the inside condition sets the edge from m = {mg[H[:,5]>0].min():.3g}")
    for f, a0 in A0.items():
        for mu in MU:
            row = []
            for lg in range(7, 13): m = KM * 10 ** lg / a0 * (mu / 1e3) ** 2; h = halo(m, th, fam); row.append(f"{h[0]/mu*1e3:6.1f} ({h[1]:.3f}, {1/h[1] if h[1] else 0:5.1f})")
            P(f"theta {th:g} {f:9s} mu {mu:4g}: edge kpc (pull/a0, charge/baryons) at M_b 1e7..1e12: " + "  ".join(row))
if mode == "second":                                                                      # the outside by minimising its energy, eta from its closed form and derivatives by differences: no use of W, of the inverted flux or of the inward integration
    J = lambda v: v * v / 2 - v + np.log1p(v)
    def en(v, s): a = u1of(s, th); X = a * a / (1 + a); g = lambda w: Jp(a) * (a - w) - (J(a) - J(w)); return v * v / 2 - J(v) + np.where(v >= a, 0, th * np.where(v >= X, g(v), g(X) + X - np.log1p(X) - v + np.log1p(v)))
    worst = 0
    for m in (1e-6, 1e-4, 3e-3, 0.05):
        R, uR, SR, q, X, _ = halo(m, th, fam); y = np.concatenate([np.geomspace(R, 1.2, 700), np.linspace(1.2, 14, 900)[1:]]); h = np.diff(y); c = 0.5 * (y[1:] + y[:-1]); wt = c * c * h; s = q * np.exp(-(y - R)) / y / (1 + R); E = lambda s: float((wt * en((s[:-1] - s[1:]) / h, (s[1:] + s[:-1]) / 2)).sum() + 0.5 * y[-1] ** 2 * (1 + 1 / y[-1]) * s[-1] ** 2 - q * s[0]); from_ = E(s)
        for it in range(200):
            v, z = (s[:-1] - s[1:]) / h, (s[1:] + s[:-1]) / 2; dv, dz = 1e-4 * v, 1e-4 * z; e = lambda i, j: en(v + i * dv, z + j * dz); eu, es = (e(1, 0) - e(-1, 0)) / (2 * dv), (e(0, 1) - e(0, -1)) / (2 * dz); eo = e(0, 0); uu, ss = (e(1, 0) - 2 * eo + e(-1, 0)) / dv ** 2, (e(0, 1) - 2 * eo + e(0, -1)) / dz ** 2; us = (e(1, 1) - e(1, -1) - e(-1, 1) + e(-1, -1)) / (4 * dv * dz); n = len(s); g = np.zeros(n); D = np.zeros(n); O = np.zeros(n - 1)
            g[:-1] += wt * (eu / h + es / 2); g[1:] += wt * (-eu / h + es / 2); uu = np.maximum(uu, 1e-3); D[:-1] += wt * (uu / h ** 2 + us / h + ss / 4); D[1:] += wt * (uu / h ** 2 - us / h + ss / 4); O += wt * (-uu / h ** 2 + ss / 4); b = y[-1] ** 2 * (1 + 1 / y[-1]); g[-1] += b * s[-1]; D[-1] += b; g[0] -= q
            from scipy.linalg import solve_banded; st = solve_banded((1, 1), np.vstack([np.r_[0, O], D, np.r_[O, 0]]), -g); t = 1.0; E0 = E(s)
            while t > 1e-6 and ((s + t * st).min() <= 0 or np.any(np.diff(s + t * st) >= 0) or E(s + t * st) > E0 + 1e-14 * abs(E0)): t /= 2
            s = s + t * st
            if np.max(np.abs(t * st / s)) < 1e-6: break
        prof = np.interp(np.log([1.3 * R, 2 * R, 4 * R]), np.log(c), np.log((s[:-1] - s[1:]) / h)); a = np.interp(np.log(q), np.log(Q[ok]), lnA[ok]); j = np.searchsorted(lnA, a); w = (a - lnA[j - 1]) / (lnA[j] - lnA[j - 1]); lu = (1 - w) * np.log(u[:, j - 1]) + w * np.log(u[:, j]); one = np.interp(-np.array([1.3 * R, 2 * R, 4 * R]), -x, lu); d = max(abs(s[0] / SR - 1), np.max(np.abs(np.exp(prof - one) - 1))); worst = max(worst, d); P(f"     m {m:.0e}: S at the edge {s[0]:.5f} against {SR:.5f}; pull at 1.3, 2, 4 R: ratio {np.round(np.exp(prof-one),4).tolist()}; {it+1} steps")
    ck(worst < 0.01, f"second method (energy minimised on a grid): largest difference {worst:.1e}")
P("ALL PASS" if not bad else f"{bad} FAIL"); open(f"{HERE}/clf3_halo_{mode}_{th:g}.out", "w").write("\n".join(L) + "\n"); sys.exit(int(bad > 0))
