"""TCL4 blind second reader: start and centre reading, own code. Force, push, stepping, joining and loss are TCL3B's nb.py, unchanged.
CHOICES made before any run (2026-12-23):
 1. Box 81 Mpc, 128^3 places of 1.0e10 Msun (cold 8.5e9, before the split into kinds). The middle is the middle of the box, a corner of eight blocks.
 2. Blocks of 2x2x2 places. Coarse start: one cold point per block. Full start: the blocks of the fine part carry eight cold points.
    Ordinary matter: one point per block everywhere (1.25e10 Msun), as TCL3B, so that near the middle all points weigh about the same.
 3. Softening 10 kpc in full runs. Coarse runs 20 kpc: they only say which blocks end in the cluster.
 4. Fine part: blocks ending within 3 Mpc of the densest cold place in the coarse control or the coarse push run, and their 26 neighbours.
 5. Centre: every cold point within 500 kpc of the body is tried, cold mass within 100 kpc counted; the best is then moved in steps of 20, 10, 5 kpc
    while the count rises (still within 500 kpc of the body). One centre serves all radii.
 6. Ordinary mass inside R of a place at distance d from the body: shells of the body's profile, each with the share of it that lies in the ball. Free ordinary points are counted.
 7. K takes the cold mass inside R, mean not taken off (as TCL3B). Steps as TCL3B: least of 0.02 t, 0.25 sqrt(eps/a), 0.01 Gyr.
 8. Seeds 501, 502, ... in this order. M_t = 144e12 Msun.
Units: kpc, Gyr, 1e12 Msun."""
import os, sys, time
sys.dont_write_bytecode = True
for q in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[q] = '2'
ME = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(ME, '..', '..', '_external_data', 'tcl4b')
sys.path.insert(0, os.path.join(ME, '..', 'TCL3B_blind_lumpy_cluster'))
import numpy as np, nb
from scipy.spatial import cKDTree
from scipy.ndimage import binary_dilation
G, A0, MT, M0, RC, Om, Ob, H0, h, FC = nb.G, nb.A0, nb.MT, nb.M0, nb.RC, nb.Om, nb.Ob, nb.H0, nb.h, nb.FC
RAD = nb.RAD; NG, BOX = 128, 81000.; S1 = BOX / NG; RHO = RC * Om
FINE = np.geomspace(10, 4000, 60); RALL = np.r_[RAD, FINE]
top = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3

def spectrum():
    """Eisenstein and Hu 1998 without wiggles, n_s 0.965, sigma_8 0.81 today; k in 1/kpc, P in kpc^3."""
    w, wb = Om * h * h, Ob * h * h; f = wb / w
    s = 44.5 * np.log(9.83 / w) / np.sqrt(1 + 10 * wb ** .75); al = 1 - .328 * np.log(431 * w) * f + .38 * np.log(22.3 * w) * f * f
    def raw(k):
        kM = np.asarray(k) * 1e3; geff = Om * h * (al + (1 - al) / (1 + (.43 * kM * s) ** 4)); q = kM / h * (2.7255 / 2.7) ** 2 / geff
        L = np.log(2 * np.e + 1.8 * q); return kM ** .965 * (L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)) ** 2
    u = np.linspace(np.log(1e-8), np.log(.05), 60001); k = np.exp(u); s2 = np.trapz(k ** 3 * raw(k) * top(k * 8000 / h) ** 2, u) / (2 * np.pi ** 2)
    return lambda k: .81 ** 2 / s2 * raw(k)

def field(seed):
    """Field today (linear) with two bound means. Returns displacement on the places and the check numbers."""
    k = 2 * np.pi * np.fft.fftfreq(NG, S1); kr = 2 * np.pi * np.fft.rfftfreq(NG, S1); kx, ky, kz = k[:, None, None], k[None, :, None], kr[None, None, :]
    k2 = kx ** 2 + ky ** 2 + kz ** 2; k2[0, 0, 0] = 1; kk = np.sqrt(k2); P = spectrum()(kk); P[0, 0, 0] = 0
    nyq = NG // 2; P[nyq] = 0; P[:, nyq] = 0; P[:, :, nyq] = 0                   # waves without a partner are left out
    d = np.fft.rfftn(np.random.default_rng(seed).standard_normal((NG,) * 3)) * np.sqrt(P / S1 ** 3)       # numpy's forward sum: field = 1/N^3 sum d exp(ikx)
    mult = np.full(kr.shape, 2.); mult[0] = 1; mid = (NG / 2 - .5) * S1; ph = np.exp(1j * (kx + ky + kz) * mid)
    R = [(3 * m / (4 * np.pi * RHO)) ** (1 / 3) for m in (M0, M0 / 8)]; W = [top(kk * r) for r in R]
    mean = lambda f: np.array([(mult * (f * ph).real * w).sum() / NG ** 3 for w in W]); C = np.array([[(mult * P * a * b).sum() for b in W] for a in W]) / BOX ** 3
    Dz = nb.grow(nb.ZOBS) / nb.grow(0); want = np.array([1.686, 1.686 * 8 ** .25]) / Dz; old = mean(d); lam = np.linalg.solve(C, want - old)
    d = d + P / S1 ** 3 * np.conj(ph) * (lam[0] * W[0] + lam[1] * W[1]); new = mean(d)
    psi = np.stack([np.fft.irfftn(1j * q / k2 * d, (NG,) * 3) for q in (kx, ky, kz)], -1); dl = np.fft.irfftn(d, (NG,) * 3)
    g = (np.arange(NG) - NG / 2 + .5) * S1; rr = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2)
    return psi, dict(want=want * Dz, before=old * Dz, after=new * Dz, sigma=np.sqrt(np.diag(C)) * Dz, counted=np.array([dl[rr < r].mean() for r in R]) * Dz, rms=dl.std(), R=R, chi2=float((want - old) @ lam))

def blocks(y): n = NG // 2; return y.reshape(n, 2, n, 2, n, 2, -1).mean((1, 3, 5))
def places():
    g = (np.arange(NG) - NG / 2 + .5) * S1; q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1); qb = blocks(q); return q, qb, np.sqrt((qb ** 2).sum(-1)) < (3 * 6 * M0 / (4 * np.pi * RHO)) ** (1 / 3)

def start(seed, fine=None):
    """fine: boolean per block (64^3) or None for the coarse start. Order: fine cold, heavy cold, ordinary."""
    psi, info = field(seed); q, qb, keep = places(); pb = blocks(psi); fine = np.zeros_like(keep) if fine is None else fine & keep; o = keep & ~fine
    ff = fine.repeat(2, 0).repeat(2, 1).repeat(2, 2); m = RHO * S1 ** 3; z = 30.; a = 1 / (1 + z); D = nb.grow(z) / nb.grow(0); f = (Om * (1 + z) ** 3 * H0 ** 2 / nb.H(z) ** 2) ** .55
    Q = np.concatenate([q[ff], qb[o], qb[keep]]); S = np.concatenate([psi[ff], pb[o], pb[keep]]); nf, no, nk = int(ff.sum()), int(o.sum()), int(keep.sum())
    ms = np.r_[np.full(nf, m * FC), np.full(no, 8 * m * FC), np.full(nk, 8 * m * (1 - FC))]
    x = a * (Q + D * S); v = nb.H(z) * x + a * f * nb.H(z) * D * S; info.update(m=m, nfine=nf, nheavy=no, n=len(x), mass=ms.sum() / M0)
    return x, v, ms, nf + no, nb.age(z), info

UU = np.r_[0, np.geomspace(.5, 2000, 3000)]; FU = nb.fbody(UU); FU[0] = 0
def bodymass(R, d, Rb, mb):
    """Mass of the body (inside Rb, total mb) that lies in balls of radius R whose middle is d away from it."""
    R = np.atleast_1d(np.asarray(R, float)); r = .5 * (UU[1:] + UU[:-1]) * Rb / 2000; w = np.diff(FU)
    if d < 1e-6: return mb * nb.fbody(np.minimum(R * 2000 / Rb, 2000))
    return mb * np.array([(w * np.clip((q * q - (r - d) ** 2) / (4 * r * d), 0, 1)).sum() for q in R])

def densest(x, m, body):
    """Densest cold place: most cold mass within 100 kpc, within 500 kpc of the body."""
    r2 = ((x - body) ** 2).sum(1); q = r2 < 640. ** 2; X, M = x[q], m[q]; cand = X[r2[q] < 250000.]
    if len(cand) < 3: return np.array(body), 0.
    T = [(cKDTree(X[M == u]), u) for u in np.unique(M)]; cnt = lambda p: sum(u * t.query_ball_point(p, 100., return_length=True) for t, u in T)
    c = cnt(cand); p, best = cand[c.argmax()].copy(), c.max(); E = np.concatenate([np.eye(3), -np.eye(3)])
    for st in (20., 10., 5.):
        for _ in range(20):
            t = p + st * E; t = t[((t - body) ** 2).sum(1) < 250000.]; c = cnt(t)
            if len(t) and c.max() > best * (1 + 1e-12): p, best = t[c.argmax()], c.max()
            else: break
    return p, best

def masses(S, c, R=RALL):
    """Cold and ordinary mass inside R round c in the state S of nb.Run."""
    r = np.sqrt(((S.x - c) ** 2).sum(1)); w = lambda q, m: np.array([m[q < y].sum() for y in R]); n = S.nc
    return w(r[:n], S.m[:n]), w(r[n:], S.m[n:]) + bodymass(R, np.sqrt(((S.body['x'] - c) ** 2).sum()), S.Rb(), S.body['m'])
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
