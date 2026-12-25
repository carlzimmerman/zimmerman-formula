#!/usr/bin/env python3
"""STA1, claim S5 (FROZEN_CRITERIA.md 70d4f8c8d9): plane ripples of any size on a ring of n cells, charge held still, short ripples.
  python3 -B sta1_plane.py 8 | 16 | 24 | 48 | record   -> sta1_plane_<which>.out
Units of RSG1 (slope / a0, flux D = 4 pi G P/a0, time a0/(q^2 sqrt(lam/2)), Theta = theta sqrt(lam/2)/a0): footing, lam and wave length drop out, so the runs are the same for canonical and alt.
Candidate: the slope of Y across is even, beta; the flux along is even, Q; p is the flux across; x(p) the slope across; N = beta/x(p):
  beta dp_i/dt = (f_i+ - f_i-)/h,  f = N_i N_i+1 (Theta_i+1 - Theta_i)/h,   dTheta_i/dt = (N_i+1 - 2 N_i + N_i-1)/h^2
Energy: sum of W(D_i) + Theta_i^2/2. Record (RFM3, known answer): Q dx/dt = -(f+ - f-)/h, N = Q/D_z(x).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np
from scipy.integrate import DOP853
HERE = os.path.dirname(os.path.abspath(__file__)); EPS, E0 = .003, .08; D0 = E0 / (1 + E0); LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
def D(E): return np.maximum(D0, E / (1 + E)) + EPS * E
def Einv(d):
    b = 1 + EPS - d; hi = (-b + np.sqrt(b * b + 4 * EPS * d)) / (2 * EPS); return np.where(hi > E0, hi, np.maximum((d - D0) / EPS, 0))
def ell(E): m = np.maximum(E, E0); return D0 * np.minimum(E, E0) + (m - E0) - np.log((1 + m) / (1 + E0)) + EPS * E * E / 2
def Wd(d): e = Einv(d); return e * d - ell(e)
class Plane:
    def __init__(s, x0, ang, n, record=False): s.n, s.h = n, 2 * np.pi / n; a = np.radians(ang); s.X, s.Z = x0 * np.sin(a), x0 * np.cos(a); d = D(x0); s.p0, s.Q, s.beta, s.rec, s.d0 = d * np.sin(a), d * np.cos(a), s.X, record, d; s.w = s.speed()
    def x(s, p): d = np.sqrt(p * p + s.Q ** 2); return Einv(d) * p / d
    def Dz(s, x): e = np.sqrt(x * x + s.X ** 2); return D(e) * x / e
    def speed(s):
        """angular speed of the longest small ripple, exact sum over neighbours"""
        k2 = (2 - 2 * np.cos(s.h)) / s.h ** 2; e = 1e-6
        if s.rec: return np.sqrt((s.Dz(s.Z * (1 + e)) - s.Dz(s.Z * (1 - e))) / (2 * e * s.Z)) / s.Q * k2
        return np.sqrt((s.x(s.p0 * (1 + e)) - s.x(s.p0 * (1 - e))) / (2 * e * s.p0)) / s.beta * k2
    def rhs(s, t, u, m):
        u = u.reshape(2, m, s.n); a, th = u; N = s.Q / s.Dz(a) if s.rec else s.beta / s.x(a); R = np.roll(N, -1, 1); f = N * R * (np.roll(th, -1, 1) - th) / s.h; g = (f - np.roll(f, 1, 1)) / s.h
        return np.concatenate([(-g / s.Q if s.rec else g / s.beta).ravel(), ((R - 2 * N + np.roll(N, 1, 1)) / s.h ** 2).ravel()])
    def energy(s, u, m): p, th = u.reshape(2, m, s.n); return (Wd(np.sqrt(p * p + s.Q ** 2)) - Wd(s.d0) + th * th / 2).sum(1)
    def run(s, u0, m, T, tol=1e-11):
        """until T or until a flux (record: slope) reaches zero; m starts side by side. Largest size and largest loss of energy on the way"""
        base = s.Z if s.rec else s.p0; q = DOP853(lambda t, u: s.rhs(t, u, m), 0, u0.ravel(), T, rtol=tol, atol=tol * base * 1e-2); e0 = None if s.rec else s.energy(u0, m); big = np.abs(u0[0] / base - 1).max(1); loss = 0.; n = 0
        with np.errstate(all="ignore"):
            while q.status == "running":
                q.step(); n += 1; a = q.y.reshape(2, m, s.n)[0]
                if q.status == "failed" or not np.isfinite(q.y).all() or a.min() < 1e-3 * base: return q.t, True, big, loss, n
                big = np.maximum(big, np.abs(a / base - 1).max(1))
                if not s.rec and n % 20 == 0: loss = max(loss, (np.abs(s.energy(q.y, m) / e0 - 1)).max())
        return q.t, False, big, loss, n
def job(a):
    x0, ang, n, kind, size = a; s = Plane(x0, ang, n, kind == "record"); z = np.arange(n) * s.h; per = 2 * np.pi / s.w
    if kind == "record": u = np.array([[s.Z * (1 + size * np.cos(z))], [np.zeros(n)]]); r = s.run(u, 1, 60 / s.w); return a, r[0] * s.w, r[1], r[2].max() / size, 0, r[4]
    if kind == "smooth":                                                       # three starts: flux only, clock only, both (a travelling one)
        c = size * s.p0 * np.cos(z); dW = 1 / (s.beta * s.w) * (2 - 2 * np.cos(s.h)) / s.h ** 2; t = c / dW * 1.; u = np.array([[s.p0 + c, s.p0 + 0 * c, s.p0 + c], [0 * z, t, np.roll(t, n // 4)]]); m = 3
    else: g = np.random.default_rng(int(1000 * x0) + ang * 7 + n); m = 200; v = g.uniform(-1, 1, (2, m, n)); v -= v.mean(2, keepdims=True); u = np.array([s.p0 * (1 + size * v[0]), size * s.p0 / (s.beta * s.w) * v[1]])
    t, end, big, loss, k = s.run(u, m, 20 * per); return a, t / per, end, (big / size).max(), loss, k
def main(w):
    if w == "record": jobs = [(x, a, n, "record", .01) for n in (8, 16, 24) for x in (.3, 1., 10.) for a in (0, 45, 80)]
    else: n = int(w); jobs = [(x, a, n, k, s) for x in (.3, 1., 10.) for a in (45, 80) for k, s in (("smooth", .01), ("rough", .001), ("smooth", .1), ("smooth", .3), ("smooth", .6))]
    with Pool(4 if w == "48" else 2) as p: res = p.map(job, jobs, chunksize=1)
    if w == "record":
        for a, t, end, big, _, k in res: say("  RFM3's own pair: pull %-4g angle %-3d cells %-3d 1 per cent: %s after %.2f growth times" % (a[0], a[1], a[2], "ENDS" if end else "goes on", t))
        ok("KNOWN ANSWER", all(r[2] for r in res), "RFM3's plane ripples end, %d of %d" % (sum(r[2] for r in res), len(res)))
    else:
        for a, t, end, big, loss, k in res: say("  pull %-4g angle %-3d %-6s %-5g: %s at %.4g periods of the slowest; largest size %.2f times the start's scale; energy kept to %.1e; %d steps" % (a[0], a[1], a[3], a[4], "ENDS" if end else "goes on", t, big, loss, k))
        v = [r for r in res if r[0][4] <= .01]; ok("S5, %s cells" % w, not any(r[2] for r in v) and max(r[4] for r in v) < 1e-6, "voting starts that end: %d of %d settings; energy kept to %.1e" % (sum(r[2] for r in v), len(v), max(r[4] for r in v)))
        for x in (.3, 1., 10.):
            for a in (45, 80):
                s = Plane(x, a, int(w)); m = int(w); q = s.p0 * m / (m - 1); f = Wd(np.sqrt(q * q + s.Q ** 2)) * (m - 1) + Wd(s.Q) - m * Wd(s.d0); amp = np.array([Wd(np.sqrt((s.p0 * (1 + c * np.cos(np.arange(m) * s.h))) ** 2 + s.Q ** 2)).sum() - m * Wd(s.d0) for c in np.linspace(0, .999, 400)]); c = np.interp(f, amp, np.linspace(0, .999, 400)); say("  pull %-4g angle %d: a ripple whose energy is below %.4g cannot bring any cell's flux to zero; as a smooth start that is %s" % (x, a, f, "%.0f per cent" % (100 * c) if c < .998 else "any size up to 99 per cent"))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: STA1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "sta1_plane_%s.out" % w), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1]))
