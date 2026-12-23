#!/usr/bin/env python3
"""OPR6B: the halo that the action makes for one mu_K, by a single shot from far outside inward (PLAN.md, step 1).
Criteria section 2: r < R_3: F = r^2 mu(g) g, F' = -k^2 Xi r^2, F(0) = G M_b; r > R_3: H = r^2 h/(1+h), H' = +k^2 Xi r^2;
Xi and Xi' continuous at R_3; Xi ~ -C exp(-k r)/r far away. Unknown: C, the root of F(0) = G M_b.
Many bodies are solved at once (arrays). Lengths kpc, pulls a0, G M in a0 kpc^2, k = mu_K/1000 per kpc.
  python3 -I -B oprb_halo.py   -> known answers (oprb_halo.out)
Information only; adopts nothing; changes no gate word; kappa = 1/2 FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
G, MSUN, KPC = 6.6743e-11, 1.98892e30, 3.0856776e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
GRID = [0, 1, 1.5, 1.89, 1.98, 2.28, 2.5, 2.58, 3, 3.5, 4.2, 5, 6.3, 8, 10]; FLOOR = {"canonical": 2.28, "alt": 2.58}
def R3(M): return 52.7 * (np.asarray(M, float) / 1e10) ** (1 / 3)
def gm(M, f): return G * np.asarray(M, float) * MSUN / A0[f] / KPC ** 2
def law(n): n = np.asarray(n, float); return n / 2 + np.sqrt(n * n / 4 + n)

def rk4(fun, u0, u1, n, y, keep=False):
    """fixed-step RK4 in u, arrays; y is a list of two arrays"""
    h = (u1 - u0) / n; u = u0.copy(); a, b = y[0].copy(), y[1].copy(); out = [(u.copy(), a.copy(), b.copy())] if keep else None
    for _ in range(n):
        k1 = fun(u, a, b); k2 = fun(u + h / 2, a + h / 2 * k1[0], b + h / 2 * k1[1])
        k3 = fun(u + h / 2, a + h / 2 * k2[0], b + h / 2 * k2[1]); k4 = fun(u + h, a + h * k3[0], b + h * k3[1])
        a = a + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); b = b + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); u = u + h
        if keep: out.append((u.copy(), a.copy(), b.copy()))
    return a, b, out

NOUT, NIN, TMIN = 500, 700, 1e-4
def shoot(lnC, GM, k, R, keep=False):
    """returns F(0)/GM - 1 (inf where the outside needs h beyond all bounds) and, if keep, the inside"""
    r0 = np.maximum(25.0 / k, 3 * R); x0 = k * r0
    lp = lnC - x0 - np.log(r0); lH = lnC - x0 + np.log1p(x0)                      # p = -Xi; linear tail, H = r^2 h
    bad = np.zeros(len(GM), bool)
    def fo(u, lp, lH):
        r = np.exp(u); y = np.exp(np.minimum(lH - 2 * u, 1.0)); bad[y >= 0.999] = True; y = np.minimum(y, 0.999)
        h = y / (1 - y); p = np.exp(np.minimum(lp, 600)); return -r * h / p, -k ** 2 * p * r ** 3 * np.exp(-np.minimum(lH, 600))
    lp, lH, _ = rk4(fo, np.log(r0), np.log(R), NOUT, [lp, lH])
    y = np.minimum(np.exp(np.minimum(lH - 2 * np.log(R), 0)), 0.999); g = y / (1 - y)
    F = R ** 2 * g * g / (1 + g); p = np.exp(np.minimum(lp, 600))                 # Xi and Xi' continuous; H jumps to F
    def fi(u, p, F):
        r = np.exp(u); g = law(np.maximum(F, 0) / r ** 2); return -r * g, k ** 2 * p * r ** 3
    p, F, out = rk4(fi, np.log(R), np.log(R * TMIN), NIN, [p, F], keep)
    rm = R * TMIN; F0 = F - k ** 2 * p * rm ** 3 / 2                              # p ~ GM/r at the centre
    return np.where(bad, np.inf, F0 / GM - 1), out

def solve(M, mu, f):
    """M (Msun), mu (per Mpc) arrays of one length. Returns r (kpc, rising, incl. R_3), mass inside r (Msun), F, Xi: arrays (n, NIN+1)"""
    M = np.atleast_1d(np.asarray(M, float)); mu = np.broadcast_to(np.asarray(mu, float), M.shape).copy(); GM = gm(M, f); R = R3(M)
    t = np.exp(np.linspace(np.log(TMIN), 0, NIN + 1)); r = R[:, None] * t; mass = np.empty_like(r); Fa = np.empty_like(r); Xi = np.full_like(r, np.nan)
    z = mu == 0
    if z.any(): Fa[z] = GM[z][:, None]; mass[z] = law(GM[z][:, None] / r[z] ** 2) * r[z] ** 2
    s = ~z
    if s.any():
        gM, k, Rs = GM[s], mu[s] / 1e3, R[s]; x = k * Rs
        c = np.log(law(gM / Rs ** 2) * Rs ** 2) + x - np.log1p(x); step = 0.05
        lo, hi = c - step, c + step; flo, _ = shoot(lo, gM, k, Rs); fhi, _ = shoot(hi, gM, k, Rs)
        for _ in range(200):
            a, b = flo > 0, fhi < 0
            if not (a.any() or b.any()): break
            if a.any(): hi = np.where(a, lo, hi); fhi = np.where(a, flo, fhi); lo = np.where(a, lo - 2 * step, lo); flo2, _ = shoot(lo, gM, k, Rs); flo = np.where(a, flo2, flo)
            if b.any(): lo = np.where(b, hi, lo); flo = np.where(b, fhi, flo); hi = np.where(b, hi + 2 * step, hi); fhi2, _ = shoot(hi, gM, k, Rs); fhi = np.where(b, fhi2, fhi)
            step *= 1.5
        assert np.all(flo <= 0) and np.all(fhi >= 0), "no bracket"
        side = np.zeros(len(gM), int)
        for it in range(80):                                                       # Illinois rule, bisection where a side is infinite
            fin = np.isfinite(fhi); den = np.where(fin, fhi - flo, 1.0); den = np.where(den == 0, 1.0, den)
            m = np.where(fin, (lo * np.where(fin, fhi, 0) - hi * flo) / den, (lo + hi) / 2); m = np.where((m > lo) & (m < hi), m, (lo + hi) / 2)
            fm, _ = shoot(m, gM, k, Rs); up = fm > 0
            hi, fhi, lo, flo = np.where(up, m, hi), np.where(up, fm, fhi), np.where(up, lo, m), np.where(up, flo, fm)
            flo = np.where(up & (side == 1), flo / 2, flo); fhi = np.where(~up & (side == -1), fhi / 2, fhi); side = np.where(up, 1, -1)
            if np.all((np.abs(fm) < 1e-9) | (hi - lo < 1e-13)): break
        fm, out = shoot(m, gM, k, Rs, keep=True); none = ~(np.abs(fm) < 1e-6)           # no root: the held inside resonates (k R_3 too large), no static halo
        p = np.array([o[1] for o in out])[::-1].T; F = np.array([o[2] for o in out])[::-1].T
        mm = law(np.maximum(F, 0) / r[s] ** 2) * r[s] ** 2; mm[none] = np.nan; F[none] = np.nan; Fa[s] = F; Xi[s] = -p; mass[s] = mm
    return r, mass / (gm(1.0, f)), Fa, Xi

if __name__ == "__main__":
    import sys
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P("OPR6B halo solver, known answers. No data are read here.")
    ref = {("canonical", 9): (4.39, 6.24, 8.85), ("canonical", 10): (2.47, 3.52, 5.00), ("canonical", 11): (1.39, 1.98, 2.82),
           ("alt", 9): (4.19, 5.95, 8.43), ("alt", 10): (2.35, 3.35, 4.77), ("alt", 11): (1.32, 1.89, 2.69)}
    ok = True
    for (f, lm), want in ref.items():
        mus = np.array([w + e for w in want for e in (-0.03, -0.01, 0.01, 0.03)]); r, m, _, _ = solve(np.full(len(mus), 10.0 ** lm), mus, f)
        q = m[:, -1] / (law(gm(10.0 ** lm, f) / R3(10.0 ** lm) ** 2) * R3(10.0 ** lm) ** 2 / gm(1.0, f)) - 1
        got = [float(np.interp(x, q[4 * i:4 * i + 4], mus[4 * i:4 * i + 4])) for i, x in enumerate((0.05, 0.10, 0.20))]
        p = all(abs(a - b) <= 0.02 for a, b in zip(got, want)); ok &= p
        P(f"1. {f:9s} 1e{lm}: mu_K at 5/10/20 per cent = {got[0]:.3f} {got[1]:.3f} {got[2]:.3f}; CLF2 {want} -> {'PASS' if p else 'FAIL'}")
    for f in FOOTS:
        M = np.array([1e9, 6e10, 1e11, 1e12]); r, m, _, _ = solve(M, 1e-3, f); r0, m0, _, _ = solve(M, 0, f); e = np.abs(m / m0 - 1).max(); p = e < 1e-4; ok &= p
        P(f"3. {f}: mu_K = 1e-3 against the law, largest relative difference {e:.1e} -> {'PASS' if p else 'FAIL'}")
    NOUT, NIN = 1000, 1400; M = np.array([6e10, 6e10, 1e11, 1e11, 5.8e11]); mu = np.array([2.5, 10, 2.5, 10, 10]); a = solve(M, mu, "canonical")[1][:, -1]
    NOUT, NIN = 500, 700; b = solve(M, mu, "canonical")[1][:, -1]; e = np.abs(a / b - 1).max(); ok &= e < 1e-6; P(f"   twice the steps: largest change of M(R_3) {e:.1e} -> {'PASS' if e < 1e-6 else 'FAIL'}")
    P("   M(R_3)/M_b and pull at R_3 over the law's, for 10^10.775 and 10^10.953:")
    for f in FOOTS:
        for lm in (10.775, 10.953):
            r, m, _, _ = solve(np.full(len(GRID), 10 ** lm), GRID, f); P(f"   {f:9s} {lm}: " + " ".join(f"{g:g}:{x:.3f}({x / (m[0, -1] / 10 ** lm):.3f})" for g, x in zip(GRID, m[:, -1] / 10 ** lm)))
    lm = np.arange(11.5, 12.61, 0.05)
    for f in FOOTS: P(f"   {f}: largest log M_b with a static halo (steps of 0.05, up to 12.6): " + ", ".join(f"mu_K {g:g}: {lm[np.isfinite(solve(10 ** lm, g, f)[1][:, -1])].max():.2f}" for g in GRID[-5:]))
    P("ALL PASS" if ok else "A KNOWN ANSWER FAILED: no data are read"); open("oprb_halo.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)
