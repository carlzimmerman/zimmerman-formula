"""SYN12 shared parts: constants, catalogue, grid solve of the baryon-only law. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, scipy.fft as sf
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
CD = os.path.join(REPO, "campaign_fresh_gravity", "CFG393_group_catalogue_rar", "data")
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, h = 0.315, 0.674; H0 = h * 1e5 / MPC; FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
XI = {("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}   # NWT26 lens edges
def cterm(foot, n, z=0.03): return 0.0 if n == 0 else 4.5 * XI[(foot, n)] * (Om * (1 + z) ** 3 + 1 - Om) ** (n / 2) * (H0 / C * MPC) ** 2   # per Mpc^2
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5            # nu - 1 of g^2/(a0+g) = g_N
GM = G * MS / MPC ** 2                               # g = GM * M[Msun] / r[Mpc]^2 in m/s^2
def fl(s):
    try: return float(s)
    except (TypeError, ValueError): return float("nan")
def tsv(p):
    rows, hdr, skip = [], None, 0
    for line in open(p, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        t = [q.strip() for q in line.rstrip("\n").split("\t")]
        if hdr is None: hdr, skip = t, 2; continue
        if skip: skip -= 1; continue
        rows.append(dict(zip(hdr, t)))
    return rows
def unit(ra, de): r, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
def baryons(ms): return ms * (1 + np.minimum(10 ** (6.63 - 0.69 * np.log10(ms)), 10.0))

def catalogue(extra=0.0, seed=12, msmin=1e10, msmax=5e10, members=False):
    """positions [Mpc], baryons [Msun] of all sources; target indices; group positions and total masses for the template"""
    rng = np.random.default_rng(seed); g2, g3 = tsv(os.path.join(CD, "kt2017_table2.tsv")), tsv(os.path.join(CD, "kt2017_table3.tsv"))
    H = float(np.median([fl(g["VLS"]) / fl(g["Dist"]) for g in g2 if fl(g["Dist"]) > 1 and fl(g["VLS"]) > 500]))
    grp = {}
    for g in g2:
        D = fl(g["Dist"]); D = D if D > 0 else max(fl(g["VLS"]), 50.0) / H; D = max(D + extra * rng.normal(), 0.3)
        Rg = fl(g["Rg"]); grp[g["PGC1"]] = dict(D=D, u=unit(fl(g["_RA.icrs"]), fl(g["_DE.icrs"])), Rg=Rg if Rg == Rg else 0.0, M=10 ** fl(g["logMK"]) if fl(g["logMK"]) == fl(g["logMK"]) else 0.0)
    gal = []
    for r in g3:
        if r["PGC1"] not in grp: continue
        q = grp[r["PGC1"]]; lk = fl(r["logK"])
        if not lk == lk:
            k = fl(r["Ksmag"])
            if not k == k: continue
            lk = 0.4 * (3.28 - (k - 5 * math.log10(q["D"]) - 25))
        gal.append((r["PGC1"], lk, unit(fl(r["RAJ2000"]), fl(r["DEJ2000"])), fl(r["TT"]), abs(fl(r["GLAT"])), r["PGC"]))
    best = {}
    for i, q in enumerate(gal):
        if q[0] not in best or q[1] > gal[best[q[0]]][1]: best[q[0]] = i
    Mst = 0.6 * 10 ** np.array([q[1] for q in gal]); Mb = baryons(Mst); X = np.zeros((len(gal), 3)); is_t = np.zeros(len(gal), bool)
    for i, q in enumerate(gal):
        g = grp[q[0]]; b = best[q[0]] == i; disc = q[3] >= 1 and msmin <= Mst[i] <= msmax and 6 <= g["D"] <= 30 and q[4] > 20
        is_t[i] = disc and (not b if members else b)
        X[i] = q[2] * (g["D"] + (0 if b else rng.normal() * g["Rg"] / math.sqrt(2)))
    if not members:                                   # satellites of a lone target sit on it, and do not pull
        for i in np.where(is_t)[0]:
            for j in range(len(gal)):
                if j != i and gal[j][0] == gal[i][0]: X[j] = X[i]
    keep = (np.linalg.norm(X, axis=1) < RS); idx = np.cumsum(keep) - 1
    T = [idx[i] for i in np.where(is_t)[0] if keep[i]]
    ng = {}
    for q in gal: ng[q[0]] = ng.get(q[0], 0) + 1
    names = [k for k in grp if np.linalg.norm(grp[k]["u"] * grp[k]["D"]) < RS]; own = {k: i for i, k in enumerate(names)}
    ids = [q[0] for q, k in zip(gal, keep) if k]
    return dict(X=X[keep], M=Mb[keep], Ms=Mst[keep], T=np.array(T), pgc=np.array([q[5] for q, k in zip(gal, keep) if k]), own=np.array([own.get(ids[t], -1) for t in T]),
                GX=np.array([grp[k]["u"] * grp[k]["D"] for k in names]), GMt=np.array([grp[k]["M"] for k in names]), nm=np.array([ng[ids[t]] for t in T]), H=H)
BOX, RS = 100.0, 46.0
class Grid:
    def __init__(s, N, box=BOX):
        s.N, s.box, s.d = N, box, box / N; k = 2 * np.pi * sf.fftfreq(N, s.d).astype(np.float32); kz = 2 * np.pi * sf.rfftfreq(N, s.d).astype(np.float32)
        for q in (k, kz): q[np.abs(np.abs(q) - np.pi / s.d) < 1e-4] = 0
        s.k = (k[:, None, None], k[None, :, None], kz[None, None, :]); s.k2 = s.k[0] ** 2 + s.k[1] ** 2 + s.k[2] ** 2; s.k2[s.k2 == 0] = np.inf
    def sten(s, X):                                    # Gaussian blob, sigma = 1 cell, 9^3 points
        u = (np.atleast_2d(X) + s.box / 2) / s.d; i0 = np.rint(u).astype(int); o = np.arange(-4, 5); w = np.exp(-0.5 * (i0[:, :, None] + o - u[:, :, None]) ** 2); w /= w.sum(2, keepdims=True); return (i0[:, :, None] + o) % s.N, w
    def deposit(s, X, M):
        I, w = s.sten(X); r = np.zeros((s.N,) * 3); ww = np.einsum("a,ai,aj,ak->aijk", M, w[:, 0], w[:, 1], w[:, 2])
        np.add.at(r, (I[:, 0][:, :, None, None], I[:, 1][:, None, :, None], I[:, 2][:, None, None, :]), ww); return r / s.d ** 3
    def pick(s, F, X):
        I, w = s.sten(X); return np.einsum("aijk,ai,aj,ak->a", F[I[:, 0][:, :, None, None], I[:, 1][:, None, :, None], I[:, 2][:, None, None, :]], w[:, 0], w[:, 1], w[:, 2])
    def grad(s, phi): return [sf.irfftn(1j * k * phi, s=(s.N,) * 3) for k in s.k]
    def flux(s, w, g): return sum(1j * k * sf.rfftn(w * q) for k, q in zip(s.k, g))              # div(w g) in Fourier space
    def force(s, eta, X): return np.stack([s.pick(sf.irfftn(-1j * k * eta, s=(s.N,) * 3), X) for k in s.k], -1)
    def solve(s, rho, a0, c, X, tol=3e-3, outer=25, inner=4):
        """rho in Msun/Mpc^3 (mean already removed as wanted). Average of -grad eta over the blobs at X, in m/s^2.
        lap phi = 4 pi G rho + c eta, lap eta = div(w grad phi), w = nu - 1.  With c > 0: k^4 phi - c div(w grad phi) = -k^2 S, a convex problem: w is frozen, a few conjugate gradient steps, w renewed."""
        src = sf.rfftn((4 * np.pi * GM * rho).astype(np.float32)); k2 = np.where(np.isfinite(s.k2), s.k2, 0).astype(np.float32); phi = -src / s.k2
        wt = lambda g: W((np.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2) + 1e-22) / a0).astype(np.float32)
        if c == 0: g = s.grad(phi); return s.force(-s.flux(wt(g), g) / s.k2, X), 1, 0.0
        dot = lambda a, b: float(np.sum(a.real * b.real + a.imag * b.imag, dtype=np.float64)); last = None; b = -k2 * src; e = 1.0; phi = -src / (s.k2 + c * 10)
        for it in range(outer):
            w = wt(s.grad(phi)); wb = float(np.median(w)); pre = 1 / (s.k2 ** 2 + c * wb * s.k2); A = lambda p: k2 ** 2 * p - c * s.flux(w, s.grad(p))
            r = b - A(phi); z = pre * r; p = z.copy(); rz = dot(r, z)
            for _ in range(inner):
                q = A(p); al = rz / dot(p, q); phi = phi + al * p; r = r - al * q; z = pre * r; n = dot(r, z); p = z + n / rz * p; rz = n
            g = s.grad(phi); f = s.force(-s.flux(wt(g), g) / s.k2, X)
            if last is not None:
                e = float(np.sqrt(((f - last) ** 2).mean() / (f ** 2).mean()))
                if e < tol: return f, it + 1, e
            last = f
        return f, outer, e
def sphere_mean(g, X, M):
    x = (np.arange(g.N) - g.N // 2) * g.d; x = np.roll(x, 0); r = np.sqrt(x[:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2); m = np.clip((RS - r) / g.d + 0.5, 0, 1); return m * (M.sum() / (m.sum() * g.d ** 3))
