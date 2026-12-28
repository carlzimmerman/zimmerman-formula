"""WCP2: made-up galaxies through wcp2_fit. nice python3 -B wcp2_fake.py <first seed> <number> plain|rough|torn
rough: gas 0.5 kpc-like thickness, an outer disc that bends by up to 12 degrees, a lopsided gas disc, a beard of slow gas. torn: as rough, but bent by 15 to 25 degrees and turned by 20 to 35. The fit knows of none of it.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, wcp2_fit as F
from scipy.ndimage import gaussian_filter
def fake(seed, rough, torn=False):
    g = np.random.default_rng(seed); rout = np.exp(g.uniform(np.log(50), np.log(190))); inc = np.degrees(np.arccos(g.uniform(np.cos(80 * F.D2R), np.cos(32 * F.D2R)))); pa = g.uniform(0, 360); vm = np.exp(g.uniform(np.log(50), np.log(230))); rt = rout * g.uniform(.08, .3); sl = g.uniform(-.05, .15); sv = g.uniform(8, 12)
    nr = int(np.ceil(1.35 * rout / F.RING)); rc = F.RING * (np.arange(nr) + .5); V = vm * np.sqrt(1 - np.exp(-(rc / rt) ** 1.3)) * (np.maximum(rc, 5) / rout) ** sl
    h = rout / g.uniform(1.6, 2.6); s = np.exp(-rc / h) * (1 - .5 * np.exp(-(rc / (.3 * rout)) ** 2)); s *= g.uniform(.8, 1.6) / np.interp(rout, rc, s); s = np.minimum(s, 12.)              # gas near 1 Msun/pc2 at rout
    n = int(2 * np.ceil((nr * F.RING + 45) / F.PIX) + 1); f0 = F.C and 1420.40575e6 / (1 + g.uniform(1000, 7000) / F.C); nz = int(2 * np.ceil((vm * 1.2 + 90) / 3.9)); fr = f0 + (np.arange(nz) - nz / 2) * 18518.5; v = F.C * (f0 / fr[::-1] - 1); e = np.r_[v[0] - (v[1] - v[0]) / 2, (v[1:] + v[:-1]) / 2, v[-1] + (v[-1] - v[-2]) / 2]
    c = np.array([n / 2 + g.uniform(-1, 1), n / 2 + g.uniform(-1, 1)]); q = [c[0], c[1], g.uniform(-15, 15), inc, pa]; bend = ((g.uniform(15, 25) * g.choice([-1, 1]), g.uniform(20, 35) * g.choice([-1, 1])) if torn else (g.uniform(-12, 12), g.uniform(-15, 15))) if rough else None
    B = F.basis(q, V, sv, e, (n, n), nr, thick=g.uniform(2, 8) if rough else 0, bend=bend, rng=g); M = np.tensordot(s, B, (0, 0))
    if rough: M = .88 * M + .12 * np.tensordot(s, F.basis(q, .7 * V, 2 * sv, e, (n, n), nr, bend=bend), (0, 0)); X = np.arange(n) - c[0]; M = M * np.clip(1 + g.uniform(-.3, .3) * X[None, :, None] / (rout / F.PIX), .3, 1.7)
    M = np.moveaxis(M, 2, 0); N = gaussian_filter(g.normal(size=M.shape), (0, F.SB, F.SB)); N *= 1.75e-3 / N.std(); return (M + N)[::-1], fr, dict(seed=seed, rout=rout, inc=inc, pa=pa, r=rc.tolist(), V=V.tolist(), sv=sv, bend=bend)
if __name__ == "__main__":
    a, n = int(sys.argv[1]), int(sys.argv[2]); kind = sys.argv[3]; rough = kind != "plain"
    for k in range(a, a + n):
        c, fr, t = fake(k, rough, kind == "torn"); o = F.fit(c, fr); print(json.dumps(dict(t=t, o=o, kind=kind)), flush=True)
