#!/usr/bin/env python3
"""SSC1 fast model: orbits of many star clusters in the galaxy's pull with a friction formula, the pull between clusters included.
Friction (Chandrasekhar's, with the density averaged where the wake forms):
  a = -4 pi G^2 m [erf X - 2X/sqrt(pi) exp(-X^2)] v / v^3 * integral over ln b of  rho_b(r) B(r, b),   b from b0 to r
  rho_b(r) = mean density on the sphere of radius b round the cluster; b0^2 = (G m/(v^2 + 2 sigma^2))^2 + softening^2; summed over what can make a wake:
  S  stars, B = 1        H  stars + halo, B = 1        L  stars, B = nu^2 of the total ordinary pull at b, sqrt(g_N(r)^2 + (G m/b^2)^2): the law strengthens
                                                            the cluster's pull on the stars and the wake's pull on the cluster
times one factor C per world, and none inside the stopping radius. C and the stopping radius come from ssc1_wake.py's runs (ssc1_calibration.json).
Units kpc, km/s, Msun. kappa = 1/2 FITTED. Adopts nothing."""
import json, os
import numpy as np, torch
from ssc1_model import Model, G, r as RR, nu, sersic3d, NS
HERE = os.path.dirname(os.path.abspath(__file__)); GY = 0.9777922
class Fast:
    def __init__(s, world, foot, C=1.0, stop=0.0, bsoft=0.005, lnfac=1.0, D=26.5, nfw=None, trunc=False, dev="cpu", ms=None):
        s.w, s.dev, s.C, s.stop, s.bsoft, s.lnfac = world, dev, C, stop, bsoft, lnfac; M = s.M = Model(foot, D) if ms is None else Model(foot, D, ms); s.T = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=dev)
        g, rhoh = M.g, M.rhoh
        if nfw: M200, c = nfw; r2 = (M200 / (4 / 3 * np.pi * 200 * 136.0)) ** (1 / 3); rs = r2 / c; mu = lambda x: np.log(1 + x) - x / (1 + x); mh = M200 * mu(RR / rs) / mu(c); rhoh = M200 / (4 * np.pi * rs ** 3 * mu(c)) / (RR / rs) / (1 + RR / rs) ** 2; g = M.gN + G * mh / RR ** 2
        rt = 150
        if trunc: rhoh = rhoh / (1 + (RR / 7) ** 12); rt = 10                                                       # the halo of the wake runs ends at about 7 kpc
        s.g = g; s.q = np.linspace(np.log(5e-3), np.log(150), 3000); I = lambda y: np.interp(np.exp(s.q), RR, y); s.sigs, s.sigh = np.maximum(M.jeans(M.rho, g, min(rt, 60)), 1), np.maximum(M.jeans(rhoh, g, rt), 1)
        K = lambda d: np.concatenate([[0], np.cumsum(0.5 * (d[1:] * RR[1:] + d[:-1] * RR[:-1]) * np.diff(RR))]) + 0.5 * d[0] * RR[0] ** 2                                       # integral of rho q dq
        s.tab = s.T(np.stack([I(g), I(M.gN), I(s.sigs), I(s.sigh), I(K(M.rho)), I(K(rhoh))])); s.a0 = M.a0; s.dq = s.q[1] - s.q[0]; s.nodes, s.wt = [s.T(a) for a in np.polynomial.legendre.leggauss(8)]
    def look(s, d): p = ((torch.log(d.clamp(min=5e-3)) - s.q[0]) / s.dq).clamp(0, 2997.9); i = p.long(); f = p - i; return s.tab[:, i] * (1 - f) + s.tab[:, i + 1] * f
    def exact(s, t, d, v2, m):
        """friction rate before the factor C: a = -rate * v"""
        v = torch.sqrt(v2).clamp(min=0.5); rate = 0
        for k in range(2 if s.w == "H" else 1):
            sg = t[2 + k]; X = v / (1.41421356 * sg); F = torch.erf(X) - 1.12837917 * X * torch.exp(-X * X); b0 = torch.sqrt((G * m / (v2 + 2 * sg ** 2)) ** 2 + s.bsoft ** 2); h = 0.5 * torch.log((d / b0).clamp(min=1.0001)); mid = torch.log(b0) + h; tot = 0
            for z, w in zip(s.nodes, s.wt):
                b = torch.exp(mid + h * z); rho = (s.look(d + b)[4 + k] - s.look((d - b).abs())[4 + k]) / (2 * d.clamp(min=5e-3) * b)
                if s.w == "L": rho = rho * (0.5 + torch.sqrt(0.25 + s.a0 / torch.sqrt(t[1] ** 2 + (G * m / b ** 2) ** 2))) ** 2
                tot = tot + w * rho
            rate = rate + 4 * np.pi * G ** 2 * m * h * tot * F / (v2 * v).clamp(min=0.1)
        return rate
    def build(s):
        """table of ln rate over ln d, ln v, ln m, made once"""
        s.ax = [(np.log(0.02), np.log(60), 140), (np.log(0.5), np.log(120), 50), (np.log(2e4), np.log(2e7), 24)]; A = [np.linspace(*a) for a in s.ax]; D, V, W = np.meshgrid(*[np.exp(a) for a in A], indexing="ij"); d = torch.tensor(D.ravel(), dtype=torch.float32); keep, s.dev = s.dev, "cpu"
        st = s.tab, s.nodes, s.wt; s.tab, s.nodes, s.wt = s.tab.cpu(), [z.cpu() for z in s.nodes], [z.cpu() for z in s.wt]; q = s.exact(s.look(d), d, torch.tensor(V.ravel() ** 2, dtype=torch.float32), torch.tensor(W.ravel(), dtype=torch.float32)); s.tab, s.nodes, s.wt = st; s.dev = keep
        s.R = torch.log(q.clamp(min=1e-12)).to(s.dev)
    def drag(s, t, d, v2, m):
        if not hasattr(s, "R"): s.build()
        idx = []; fr = []
        for y, (lo, hi, n) in zip((torch.log(d.clamp(min=1e-3)), 0.5 * torch.log(v2.clamp(min=1e-3)), torch.log(m)), s.ax): p = ((y - lo) / (hi - lo) * (n - 1)).clamp(0, n - 1.001); i = p.long(); idx.append(i); fr.append(p - i)
        n1, n2 = s.ax[1][2], s.ax[2][2]; tot = 0
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1): tot = tot + (fr[0] if a else 1 - fr[0]) * (fr[1] if b else 1 - fr[1]) * (fr[2] if c else 1 - fr[2]) * s.R[((idx[0] + a) * n1 + idx[1] + b) * n2 + idx[2] + c]
        return torch.exp(tot) * s.C * s.lnfac * (d > s.stop)
    def run(s, x, v, m, gyr, dt=0.001, pair=True, eps=0.03, keep=0):
        """x, v: (runs, clusters, 3); m: (runs, clusters) or (clusters,)"""
        x, v, m = s.T(x), s.T(v), s.T(m).expand(x.shape[:2]); n = int(round(gyr / GY / dt)); out = []
        def force(x, v):
            d = x.norm(dim=2); t = s.look(d); a = -(t[0] / d.clamp(min=5e-3))[..., None] * x
            if pair:
                D = x[:, None] - x[:, :, None]; d2 = (D ** 2).sum(3) + eps ** 2; gp = G * m[:, None] / d2
                if s.w == "L": gb = t[1][:, :, None]; gp = gp * (0.5 + torch.sqrt(0.25 + s.a0 / torch.sqrt(gb ** 2 + gp ** 2)))
                a = a + (D * (gp / torch.sqrt(d2))[..., None]).sum(2)
            return a, s.drag(t, d, (v ** 2).sum(2), m)
        a, k = force(x, v)
        for i in range(n):
            v = (v + 0.5 * dt * a) * torch.exp(-0.5 * dt * k)[..., None]; x = x + dt * v; a, k = force(x, v); v = (v * torch.exp(-0.5 * dt * k)[..., None]) + 0.5 * dt * a
            if keep and i % keep == 0: out.append(torch.cat([x, v], 2).cpu().numpy())
        return x.cpu().numpy(), v.cpu().numpy(), out
def run_c(F, x, v, m, gyr, dt=0.001, pair=True, eps=0.03, keep=0):
    """the same steps as Fast.run in compiled code (ssc1_step.c)"""
    import ctypes as c, subprocess
    so = os.path.join(os.environ.get("SSC1_CACHE", "/tmp"), "ssc1_step.so"); src = os.path.join(HERE, "ssc1_step.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", so + str(os.getpid()), src], check=True); os.replace(so + str(os.getpid()), so)
    if not hasattr(F, "R"): F.build()
    D = c.POINTER(c.c_double); p_ = lambda a: a.ctypes.data_as(D); A = lambda a: np.ascontiguousarray(a, dtype=np.float64)
    class P(c.Structure): _fields_ = [("q0", c.c_double), ("dq", c.c_double), ("nq", c.c_int), ("g", D), ("gn", D), ("lo", c.c_double * 3), ("st", c.c_double * 3), ("n", c.c_int * 3), ("R", D), ("C", c.c_double), ("stop", c.c_double), ("a0", c.c_double), ("eps2", c.c_double), ("law", c.c_int), ("pair", c.c_int)]
    t, R = A(F.tab.cpu().numpy()), A(F.R.cpu().numpy()); g, gn = A(t[0]), A(t[1]); p = P(F.q[0], F.dq, len(g), p_(g), p_(gn), (c.c_double * 3)(*[a[0] for a in F.ax]), (c.c_double * 3)(*[(a[1] - a[0]) / (a[2] - 1) for a in F.ax]), (c.c_int * 3)(*[a[2] for a in F.ax]), p_(R), float(F.C) * F.lnfac, F.stop, F.a0, eps ** 2, int(F.w == "L"), int(pair))
    x, v = A(x).copy(), A(v).copy(); m = A(np.broadcast_to(m, x.shape[:2])); n = int(round(gyr / GY / dt)); no = (n + keep - 1) // keep if keep else 0; out = np.zeros((max(no, 1), x.shape[0], x.shape[1], 6)); lib = c.CDLL(so); lib.go.argtypes = [c.POINTER(P), c.c_int, c.c_int, D, D, D, c.c_double, c.c_long, c.c_int, D]; lib.go(c.byref(p), x.shape[0], x.shape[1], p_(x), p_(v), p_(m), dt, n, keep, p_(out)); return x, v, out[:no]
def start(F, stretch, nrun, nc, rng, rt=60.0):
    """clusters with the stars' shape stretched, at rest on average in the galaxy's own pull"""
    dens = sersic3d(F.M.Re * stretch); a, b = F.M.sample(nrun * nc, dens, F.g, rt, rng); return a.reshape(nrun, nc, 3), b.reshape(nrun, nc, 3)
