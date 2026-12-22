#!/usr/bin/env python3
"""GOC2 check 4: the heavy clusters on a second telescope's map (ACT DR6 + Planck Compton-y), put through the same filter by the same code.
    python3 goc2_act.py -> goc2_act.out (about 60 s; needs goc2.py models and read first)"""
import goc2_lib as L; from goc2_lib import *; from multiprocessing import Pool; import goc2 as G2; from scipy import fft
OUT = []; P = lambda s: (OUT.append(s), print(s, flush=True)); NR = 2650                                                                                      # rows from Dec -63 to -41
class ActField(L.Field):
    """the ACT map in the shape look() wants: rings of constant declination, azimuth growing, y in 1e-6; Fourier coefficients of the whole ring"""
    def __init__(s, make=False):
        f = os.path.join(WORK, "act_rings.npz"); s.n = np.full(NR, NX); s.dec = (np.arange(NR)[::-1] - 7559.5) / 120; s.phi0 = np.full(NR, math.radians(-21599 / 120)); s.dphi = np.full(NR, math.radians(1 / 120)); s.off = np.arange(NR) * NX; s.len = np.full(NR, NX); s.sd, s.cd = np.sin(np.radians(s.dec)), np.cos(np.radians(s.dec))
        if make:
            a = np.memmap(os.path.join(ACT, "south_ComptonY.f32be"), ">f4", "r", shape=(3239, NX)); am = []; fy = open(os.path.join(WORK, "act.f32"), "wb"); fb = open(os.path.join(WORK, "act_bad.u1"), "wb")
            for k in range(0, NR, 265):                                                                                                                               # in parts, with 5 rows to spare for the 9 x 9 pixel scatter
                k0, k1 = max(k - 5, 0), min(k + 270, NR); y = np.nan_to_num(np.asarray(a[NR - k1:NR - k0], "f4")[::-1, ::-1]) * 1e6; m = uniform_filter(y, 9); bad = (uniform_filter(y * y, 9) - m * m <= (BLANK * 1e6) ** 2).astype("u1"); c = slice(k - k0, k - k0 + 265); y[c].astype("<f4").tofile(fy); bad[c].tofile(fb); am.append(fft.rfft(y[c], axis=1)[:, :MM + 1])
            fy.close(); fb.close(); np.savez(f, am=(np.concatenate(am) / NX * np.exp(-1j * np.arange(MM + 1) * s.phi0[0])).astype("c16"))
        s.am = np.load(f)["am"]; s.y = np.memmap(os.path.join(WORK, "act.f32"), "<f4", "r"); s.bad = np.memmap(os.path.join(WORK, "act_bad.u1"), "u1", "r")
def start(p): global F, PR; F, PR = ActField(), p
def one(i):
    c = G2.C; th = c["th"][i]
    if c["de"][i] - 8 * th / 60 < -62.9: return None
    q = look(F, c["ra"][i], c["de"][i], th, prof=smooth(PR, SB / th), nbr=Neighbours(c["R5"][i] * (1 + c["z"][i]), c["DA"][i], c["z"][i]), bad=F.bad); return (q[0][0], q[4][0], q[3]) if q[2].min() >= .9 else None
if __name__ == "__main__":
    c = G2.C; ActField(make=True); D = G2.real(); hv = D.take(c["M5"][D.i] > 2.5e14)
    with Pool(4, start, (shells3d(D.c5),)) as p: r = p.map(one, hv.i, chunksize=2)
    g = np.array([x is not None for x in r]); S = hv.take(g); A = c["A"][S.i]; T = 1e-6 * np.array([x[0] for x in r if x is not None]) / A[:, None]; M = np.array([x[1] for x in r if x is not None]); M[..., 8:] /= A[:, None, None]; tr = np.array([.57, .57, .57, .56, .56, .35, .35, 0, .0024, 0]); w = S.w / S.w.sum()
    o = np.r_[np.arange(8), 48, 49]; ms, ma = S.X[..., o] @ tr, M @ tr; use = XE[1:] <= 2.25; ds, da, xs, xa = w @ S.T, w @ T, w @ ms, w @ ma; q = lambda d, m: (d[use] @ m[use]) / (m[use] @ m[use]); Q = q(ds, xs) / q(da, xa); rs = np.random.default_rng(5); b = []
    for _ in range(1000): u = np.bincount(rs.integers(len(w), size=len(w)), minlength=len(w)) * w; u /= u.sum(); b.append(q(u @ S.T, u @ ms) / q(u @ T, u @ ma))
    P(f"Heavy clusters on both maps: {len(w)}. Pixel scatter ACT {np.median([x[2] for x in r if x is not None]):.1f}e-6"); P("Rings to 2.25 R500, y x 1000 over P500 R500, SPT data / template, ACT data / template (each with its own beam, same filter):")
    for t in np.where(use)[0]: P(f"  {XE[t]:.2f}-{XE[t + 1]:.2f}  SPT {1e3 * ds[t]:+8.1f} / {1e3 * xs[t]:+8.1f}   ACT {1e3 * da[t]:+8.1f} / {1e3 * xa[t]:+8.1f}")
    P(f"4. Size of the clusters' signal inside 2.25 R500, SPT over ACT: {Q:.3f} +- {np.std(b):.3f}: {'PASS' if abs(Q - 1) < .1 else 'FAIL'}")
    open(os.path.join(HERE, "goc2_act.out"), "w").write("\n".join(OUT) + "\n")
