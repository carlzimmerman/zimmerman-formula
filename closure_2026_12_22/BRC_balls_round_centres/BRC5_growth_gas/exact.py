#!/usr/bin/env python3
"""BRC5: the mesh against exact balls. Lumps made of Gaussians: blurred density, peaks (fixed-point climb, then Newton) and ball masses in closed form; the potential at a place is the change of the exact energy
when a small lump is put there. No formula for the pull is shared with the mesh. -> exact.out"""
from mesh import *
from scipy.special import erf
SR = math.sqrt(2)
def inball(d, w, r):
    """share of a Gaussian lump (width w) inside a ball of radius r at distance d"""
    d = np.maximum(d, 1e-4 * w); A = SR * w; return np.clip(.5 * (erf((r + d) / A) + erf((r - d) / A)) - w / (d * math.sqrt(2 * math.pi)) * (np.exp(-((r - d) / w) ** 2 / 2) - np.exp(-((r + d) / w) ** 2 / 2)), 0, 1)
def peaks(X, m, w, r, seeds):
    """modes of the blurred lumps for every radius; returns list of (index of r, place, blurred contrast, minus Hessian)"""
    s = r * r / 3; v = w[None, :] ** 2 + s[:, None]; x = np.repeat(seeds[None], len(r), 0).astype(float)                       # x: [nr, nseed, 3]
    def f(x): d = X[None, None] - x[:, :, None]; q = (d ** 2).sum(-1); p = m[None, None] * np.exp(-q / (2 * v[:, None])) * (2 * math.pi * v[:, None]) ** -1.5; return d, p
    for _ in range(300): d, p = f(x); W = p / v[:, None]; x = (W[..., None] * X[None, None]).sum(2) / W.sum(2)[..., None]
    I3 = np.eye(3)
    for _ in range(6):
        d, p = f(x); W = p / v[:, None]; g = (W[..., None] * d).sum(2); H = (W[..., None, None] * (I3 - d[..., :, None] * d[..., None, :] / v[:, None, :, None, None])).sum(2); st = np.linalg.solve(H + 1e-12 * np.trace(H, axis1=-2, axis2=-1)[..., None, None] * I3, g[..., None])[..., 0]; L = np.sqrt((st ** 2).sum(-1, keepdims=True)); st *= np.minimum(1, .3 * r[:, None, None] / np.maximum(L, 1e-300)); ok = np.linalg.eigvalsh(H)[..., :1] > 0; x = x + np.where(ok, st, 0)
    d, p = f(x); W = p / v[:, None]; H = (W[..., None, None] * (I3 - d[..., :, None] * d[..., None, :] / v[:, None, :, None, None])).sum(2); g = (W[..., None] * d).sum(2); good = (np.linalg.eigvalsh(H)[..., 0] > 0) & (np.sqrt((g ** 2).sum(-1)) < 1e-6 * p.sum(-1) / r[:, None])
    for j in range(1, x.shape[1]):
        for i in range(j): good[:, j] &= ~(good[:, i] & (np.sqrt(((x[:, i] - x[:, j]) ** 2).sum(-1)) < 1e-3 * r))
    return x, p.sum(-1), H, good
def energy(X, mb, mc, w, V, law, a, a0, r, dl, sig=SIG0):
    """T over the mean density, (Mpc H0)^2 Mpc^3; masses in mean density of all matter times Mpc^3"""
    al = a0 / (H0 ** 2 * MPC); kap = .5 * Om * r / (a * a * al); wr = a * dl * r; wr[0] *= .5; wr[-1] *= .5; P = wr * al * 4 * math.pi / 3 * r ** 3; vol = 4 * math.pi / 3 * r ** 3; U = 0; mt = mb + mc
    for k in ((2,) if law == "T2" else (1,) if law == "T1" else (1, 2)):
        m = mt if k == 2 else mb; md = 1. if k == 2 else fb; x, b, H, ok = peaks(X, m, w, r, X[:-1]); con = b / md + 1 - m.sum() / V / md; D = np.sqrt(np.maximum(np.linalg.det(H / md * (r * r / 3)[:, None, None, None]), 0)) * (con + (X2 if k == 2 else X1)) ** -1.5; dist = np.sqrt(((X[None, None] - x[:, :, None]) ** 2).sum(-1)); F = inball(dist, w[None, None], r[:, None, None])
        t = lambda q: (F * q[None, None]).sum(-1) / vol[:, None] - q.sum() / V                         # contrast in the ball, in units of the mean of all matter
        if k == 2: y = np.maximum(kap[:, None] * t(mt), 1e-30); v = P[:, None] * LAW(2, sig).at(y)[1] / kap[:, None] * (t(mt) > 0)
        else:
            q = LAW(1); y = np.maximum(kap[:, None] * t(mb), 1e-30); c = kap[:, None] * np.maximum(t(mc), 0); e, I = q.at(y); lc = np.log(np.maximum(c, 1e-300)); f = (lc - q.LE0) / q.DE; L1 = np.where(f <= 0, q.inv[0] + 2 * (lc - q.LE0), np.interp(f, np.arange(q.NE), q.inv)); y1 = np.exp(L1); on = (c < e) & (t(mb) > 0) & (y1 < y); v = np.where(on, P[:, None] / kap[:, None] * (I - np.where(c > 0, q.at(np.maximum(y1, 1e-60))[1], 0) - c * (y - y1)), 0)
        U += float((v * D * ok).sum())
    return U
LUMPS = {"one": [(0, 0, 0, 400., 1.)], "one, wide": [(.13, .22, -.31, 400., 2.5)], "two unequal": [(-2.6, .2, .1, 300., .9), (3.1, -.3, .2, 100., .7)], "three": [(-1.5, -1.2, 0, 300., 1.), (2.5, -.8, .4, 200., .8), (.3, 2.9, -.5, 120., .8)]}       # x, y, z in Mpc, mass (mean density Mpc^3), width
if __name__ == "__main__":
    OUT = []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    n, box = 64, 40.; a = 1.; foot = sys.argv[1] if len(sys.argv) > 1 else "canonical"; a0 = FOOT[foot]; rng = np.random.default_rng(5); P(f"BRC5 mesh against exact balls, {foot}. Box {box:g} Mpc, {n}^3, cell {box/n:.3f}, z 0; lumps of 100 to 400 mean-density Mpc^3 = {100*RHOM*MPC**3/MS:.1e} to {400*RHOM*MPC**3/MS:.1e} Msun, ordinary share the cosmic one, 1.3 times narrower. Pull on ordinary (b) and cold (c) matter; error = length of the difference over length of the exact pull")
    ALL = {}
    for rmn in (RMIN,):
        M = Mesh(n, box, .2, rmn); ax = (np.arange(n) - n // 2) * M.cell; rf = np.exp(np.linspace(math.log(M.r[0]), math.log(M.r[-1]), 260)); dl = math.log(rf[1] / rf[0])
        for nm, Lp in LUMPS.items():
            A = np.array(Lp); off = np.array([.21, -.17, .09]) * M.cell; X0 = A[:, :3] + off; w0 = A[:, 4]; Xb, Xc = X0, X0; X = np.concatenate([X0, X0]); w = np.concatenate([w0 / 1.3, w0]); mb = np.concatenate([fb * A[:, 3], 0 * A[:, 3]]); mc = np.concatenate([0 * A[:, 3], (1 - fb) * A[:, 3]])
            def field(m): return sum(q * np.exp(-((ax[:, None, None] - p[0]) ** 2 + (ax[None, :, None] - p[1]) ** 2 + (ax[None, None, :] - p[2]) ** 2) / (2 * u * u)) * (2 * math.pi * u * u) ** -1.5 for p, q, u in zip(X, m, w))
            kb, kc = M.fft((1 + (field(mb) - mb.sum() / box ** 3) / fb).astype(np.float32)), M.fft((1 + (field(mc) - mc.sum() / box ** 3) / (1 - fb)).astype(np.float32))
            pts = [];
            while len(pts) < 10:
                u = rng.standard_normal(3); u /= np.sqrt((u ** 2).sum()); c = X0[rng.integers(len(X0))]; i = np.round((c + u * rng.uniform(3, 11) * M.cell) / M.cell + n // 2).astype(int); d = np.sqrt((((i - n // 2) * M.cell - X0) ** 2).sum(1)).min()
                if d >= 3 * M.cell: pts.append(i)
            for law in ("T2", "T1"):
                ob, oc = M.extra(kb, kc, a, a0, law); g = {"b": [M.grad(ob, d) for d in range(3)], "c": [M.grad(oc, d) for d in range(3)]}
                for sp in ("b", "c") if law == "T1" else ("b",):
                    me, ex = [], []
                    for i in pts:
                        def phi(x, h=.05):
                            XX = np.concatenate([X, x[None]]); ww = np.append(w, .5 * M.cell); q = 0
                            for sg in (1, -1): q += sg * energy(XX, np.append(mb, sg * h if sp == "b" else 0), np.append(mc, sg * h if sp == "c" else 0), ww, box ** 3, law, a, a0, rf.copy(), dl)
                            return -q / (2 * h)
                        x = (i - n // 2) * M.cell; e_ = .5 * M.cell; ex.append([(phi(x + e_ * np.eye(3)[d]) - phi(x - e_ * np.eye(3)[d])) / (2 * e_) for d in range(3)]); me.append([g[sp][d][tuple(i)] for d in range(3)])
                    me, ex = np.array(me), np.array(ex); L = np.sqrt((ex ** 2).sum(1)); err = np.sqrt(((me - ex) ** 2).sum(1)) / L; al_ = (me * ex).sum(1) / L ** 2; wt = L / L.sum(); ALL.setdefault((rmn, law, sp), []).append(((al_ * wt).sum(), np.median(err)))
                    P(f"smallest ball {rmn:g} cells, {nm:12s} {law} on {sp}: mesh / exact along the exact pull, mean by strength {(al_*wt).sum():.3f}, range {al_.min():.2f} to {al_.max():.2f}; error median {100*np.median(err):.1f} per cent, by strength {100*(err*wt).sum():.1f}, worst {100*err.max():.0f}")
    for k, v in ALL.items(): v = np.array(v); P(f"all lumps, smallest ball {k[0]:g} cells, {k[1]} on {k[2]}: mesh / exact {v[:, 0].mean():.3f} ({v[:, 0].min():.3f} to {v[:, 0].max():.3f}), median error {100*v[:, 1].mean():.1f} per cent")
    open(os.path.join(HERE, "exact.out"), "w").write("\n".join(OUT) + "\n")
