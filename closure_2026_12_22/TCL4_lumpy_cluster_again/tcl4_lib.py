"""TCL4 library: starts whose cluster forms in the middle, and the reading round the densest cold place. FROZEN_CRITERIA.md (ed614c371e), section 3.
Forces, push, loss and steps are TCL3's (tcl3_lib.py, unchanged). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, math, json; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/tcl4"; RUNS = BIG + "/runs"; os.makedirs(RUNS, exist_ok=True)
sys.path.insert(0, HERE + "/../TCL2_growing_cluster"); import tcl2_lib as T
G, TU, F, OM, OL, RM, A0, BODY, KL, Hof, aoft, grow, H0 = T.G, T.TU, T.F, T.OM, T.OL, T.RM, T.A0, T.BODY, T.KL, T.Hof, T.aoft, T.grow, T.H0
RAD = np.array([50., 100., 150., 200., 300., 500., 1000.]); FT = ("canonical", "alt"); KD = ("xcop", "clash"); CONDS = ((1., 1.686), (1 / 8, 1.686 * 8 ** .25))
def L3():
    sys.path.insert(0, HERE + "/../TCL3_lumpy_cluster"); import tcl3_lib; return tcl3_lib
def field(kind, seed, conds=CONDS, n=128, L=81.):
    """the drawn field with its conditions: modes, k, windows. TCL3's lumpy() with one condition is the case conds = ((1, 1.686),)"""
    L_ = L3(); B = BODY[kind]; M0 = (1 + F) * B["Mt"]; rho = RM * 1e9; ao = 1 / (1 + B["z"]); R = lambda M: (3 * M / (4 * math.pi * rho)) ** (1 / 3)
    kx = 2 * math.pi * np.fft.fftfreq(n, L / n); kz = 2 * math.pi * np.fft.rfftfreq(n, L / n); KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij"); K = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2); K[0, 0, 0] = 1
    P = L_.spectrum(K); P[0, 0, 0] = 0; th = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3; q = np.linspace(-9, 4, 6000); kk = np.exp(q); y = L_.spectrum(kk) * th(kk * 8 / (H0 * 10)) ** 2 * kk ** 3; s8 = float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(q))) / (2 * math.pi ** 2)
    P *= .81 ** 2 / s8 * (grow(ao) / grow(1.)) ** 2 / L ** 3; w = np.full(K.shape, 2.); w[..., 0] = 1; w[..., -1] = 1 if n % 2 == 0 else 2
    ph = np.exp(-1j * (KX + KY + KZ) * L / 2); W = [th(K * R(M0 * c[0])) for c in conds]; dk = L_.noise(seed, n) * np.sqrt(P); mean = lambda d: np.array([(w * (d * np.conj(ph)).real * v).sum() for v in W])
    C = np.array([[(w * P * a * b).sum() for b in W] for a in W]); c0 = mean(dk); y = np.linalg.solve(C, np.array([c[1] for c in conds]) - c0); dk = dk + P * ph * sum(a * v for a, v in zip(y, W)); return dk, (KX, KY, KZ, K), M0, rho, R, dict(sigma=np.sqrt(np.diag(C)).tolist(), drawn=c0.tolist(), got=mean(dk).tolist())
def start(kind, seed, fine=None, conds=CONDS, n=128, L=81., zi=30.):
    """fine: boolean over the n/2 cubed blocks (None: none fine; "old": TCL3's ball of 1.5 M0). Returns TCL3's tuple and the block of each place"""
    dk, (KX, KY, KZ, K), M0, rho, R, info = field(kind, seed, conds, n, L); B = BODY[kind]; ai, ao = 1 / (1 + zi), 1 / (1 + B["z"]); g = grow(ai) / grow(ao); f = (OM / ai ** 3 / (OM / ai ** 3 + OL)) ** .55
    psi = np.stack([np.fft.irfftn(1j * k / K ** 2 * dk, s=(n, n, n), axes=(0, 1, 2)) * n ** 3 for k in (KX, KY, KZ)], -1); x = np.stack(np.meshgrid(*[np.arange(n) * L / n] * 3, indexing="ij"), -1) - L / 2; m = rho * (L / n) ** 3
    blk = lambda a: a.reshape(n // 2, 2, n // 2, 2, n // 2, 2, 3).transpose(0, 2, 4, 1, 3, 5, 6).reshape(-1, 8, 3); xb, pb = blk(x), blk(psi); rb = np.linalg.norm(xb.mean(1), axis=1); keep = rb < R(6 * M0); fi = rb < R(1.5 * M0) if isinstance(fine, str) else np.zeros(len(rb), bool) if fine is None else fine.ravel() & keep; co = ~fi & keep
    q_, p_ = np.concatenate([xb[fi].reshape(-1, 3), xb[co].mean(1)]), np.concatenate([pb[fi].reshape(-1, 3), pb[co].mean(1)]); mm = np.r_[np.full(8 * fi.sum(), m), np.full(co.sum(), 8 * m)]; fn = np.r_[np.ones(8 * fi.sum(), bool), np.zeros(co.sum(), bool)]; ib = np.r_[np.repeat(np.flatnonzero(fi), 8), np.flatnonzero(co)]
    H = Hof(ai); X = 1000 * ai * (q_ + g * p_); info.update(m=m, places=len(mm), fine=int(fi.sum())); return (X, H * X + 1000 * ai * H * f * g * p_, mm, fn, info), ib
def densest(x, m, cold, c0, reach=500., h=100.):
    """the densest cold place within reach of c0: most cold mass within h"""
    r = np.sqrt(((x - c0) ** 2).sum(1)); k = cold & (r < reach + h + 1); X = x[k]; near = X[((X - c0) ** 2).sum(1) < reach ** 2]; w = np.array([m[k][((X - y) ** 2).sum(1) < h * h].sum() for y in near]); j = int(w.argmax()); return near[j], float(w[j])
def region(ends, ibs, n=128, reach=3000., grow_=1):
    """blocks whose matter ends within reach of the densest cold place in any of the coarse runs, and their neighbours"""
    q = np.zeros((n // 2,) * 3, bool).ravel()
    for o, ib in zip(ends, ibs): c, _ = densest(o["_x"], o["_m"], o["_c"], o["_b"][0]); xc = o["_x"][o["_c"]]; q[ib[((xc - c) ** 2).sum(1) < reach ** 2]] = True
    q = q.reshape((n // 2,) * 3)
    for _ in range(grow_):
        for ax in range(3): q = q | np.roll(q, 1, ax) | np.roll(q, -1, ax)
    return q
# ---------------------------------------------------------------- reading
_S = {}
def shape(kind, r):
    """share of the body inside r (kpc, for the unstretched body of 2000 kpc), as in TCL3's Body.shape"""
    if kind not in _S: B = BODY[kind]; _S[kind] = np.log(np.array(B["r"], float)), np.log(np.array(B["m"], float) / B["m"][-1])
    lr, lm = _S[kind]; l = np.log(np.maximum(r, 1e-9)); y = np.interp(l, lr, lm); return np.exp(np.where(l < lr[0], lm[0] + (l - lr[0]) * (lm[1] - lm[0]) / (lr[1] - lr[0]), y))
def body_radius(kind, t, Mb): B = BODY[kind]; Mt = B["Mt"]; return 2000 * (max(Mb, .01 * Mt) / Mt) ** (1 / 3) * (Hof(1 / (1 + B["z"])) / Hof(aoft(t / TU))) ** (2 / 3)
def share_off(kind, d, h, s):
    """share of the body inside a sphere of radius h whose centre lies d off the body's; s: 2000 / R_b"""
    if d < 1e-6: return float(shape(kind, np.array([h * s]))[0])
    e = np.linspace(max(0., d - h), d + h, 4001); M = shape(kind, e * s); r = .5 * (e[1:] + e[:-1]); f = np.where(r <= h - d, 1., np.clip((h * h - (r - d) ** 2) / (4 * r * d), 0, 1)); base = float(shape(kind, np.array([(h - d) * s]))[0]) if d < h else 0.
    if d < h: e = np.linspace(h - d, h + d, 4001); M = shape(kind, e * s); r = .5 * (e[1:] + e[:-1]); f = np.clip((h * h - (r - d) ** 2) / (4 * r * d), 0, 1)
    return base + float((np.diff(M) * f).sum())
def read(o, foot):
    """K/K_law at each reading time: round the body at all radii (qt), and at 100 kpc round the densest cold place (qd), with the body where it stands"""
    c, b = np.array([z["c"] for z in o["last"]]), np.array([z["o"] for z in o["last"]]); R2 = A0[foot] * RAD ** 2; o["qt"] = G * c / R2 / KL(G * b / R2); q = []
    for z in o["last"]:
        d, mc, mo = z["dens"]; s = 2000 / body_radius(o["kind"], z["t"], z["Mb"]); pts = mo - z["Mb"] * float(shape(o["kind"], np.array([max(100., d) * s]))[0]); mo = max(pts, 0.) + z["Mb"] * share_off(o["kind"], d, 100., s); q.append(G * mc / (A0[foot] * 1e4) / KL(G * mo / (A0[foot] * 1e4)))
    o["qd"] = np.array(q); return o
ln = lambda q: math.log(max(float(q), 1e-3))
