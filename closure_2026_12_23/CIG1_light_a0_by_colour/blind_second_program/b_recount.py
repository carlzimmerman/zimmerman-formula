"""CIG1 blind second program, part 2: source pairs round 3,000 DECADE lenses drawn at random, counted again from the raw shapes and set against the stored sums. python3 -W ignore -B b_recount.py -> b_recount.out, _external_data/cig1_blind/recount.npz
Own counting (numpy, no code of the earlier lanes). Two ways: 'sphere' = great-circle distances and bearings; 'flat' = the stored sums' own habits (flat sky, speed of light rounded to 2.998e8), to see whether they come back digit for digit.
Also a source-by-source planting of the law's light, to test that an area mean over a ring is the right model for these sums. Prints no tangential signal."""
from b_model import *
import sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, "..", "..", "..", "_external_data"); ST = os.path.join(EXT, "wfi21", "store"); RAW = os.path.join(EXT, "sup2", "raw")
OUT = []; T0 = time.time(); SEED, N = 20261223, 3000


def P(s): print(s, flush=True); OUT.append(s)


# distances: matter 0.3, H0 70, flat
C_ = 299792.458
_z = np.linspace(0, 1.5, 6001); _x3, _w3 = np.polynomial.legendre.leggauss(5); _h = _z[1]
_c = np.r_[0, np.cumsum(sum(w / 2 * _h / np.sqrt(.3 * (1 + _z[:-1] + _h * (x + 1) / 2) ** 3 + .7) for x, w in zip(_x3, _w3)))] * C_ / 70
D = lambda z: np.interp(z, _z, _c)          # Mpc
FAC = 4 * np.pi * 6.674e-11 / (2.99792458e8) ** 2 * 1.989e30 / 3.0857e22 * 1e12        # 4 pi G / c^2 per Mpc, for Msun/pc^2: 1/Sc = FAC Dl (1 - chi_l / chi_s)
KG2 = ((3.0857e16) ** 2 / 1.989e30) ** 2; CR = 2.998e8 / 2.99792458e8         # the stored sums keep weights in SI units: a unit change only; their rounded speed of light over the exact one
# published numbers of the shape catalogue: response and shear bias per distance bin and cap, mean redshift of each bin
RESP = {"n": np.array([.836, .771, .741, .621]), "s": np.array([.844, .778, .748, .626])}
MB = {"n": np.array([-.00923, -.01895, -.04004, -.03733]), "s": np.array([-.0133, -.0226, -.0367, -.0572])}
ZM = np.array([.3304, .5079, .7177, .9106])
Z = np.load(os.path.join(ST, "lens_new.npz")); n = len(Z["z"]); pick = np.sort(np.random.default_rng(SEED).choice(n, N, False)); ra, de, z = Z["ra"][pick], Z["de"][pick], Z["z"][pick]
need = np.zeros(49152, bool); need[np.load(os.path.join(EXT, "sup1", "need.npy"))] = True
names = [q for q in open(os.path.join(ST, "blocks.txt")).read().split() if need[int(q[:-4].split("_")[0]):int(q[:-4].split("_")[1]) + 1].any()]
a = np.concatenate([np.load(os.path.join(RAW, q)) for q in names]); P(f"raw shapes: {len(names)} blocks, {len(a):,} sources; the stored sums say {[int(v) for v in np.load(os.path.join(ST, 'nshape.npy'))]}")
s_ra = 95 + (a[:, 0] / 1e5 - 95) % 360; s_de = a[:, 1] / 1e5; b = (a[:, 5] - 1).astype("i1"); r = np.where(s_ra < 285, (RESP["n"] * (1 + MB["n"]))[b], (RESP["s"] * (1 + MB["s"]))[b])
e1, e2, w = a[:, 2] / 1e4 / r, a[:, 3] / 1e4 / r, a[:, 4] / 1e2 * r * r; del a, r
# sorted by strips of declination 0.05 deg, then right ascension
strip = np.floor((s_de + 90) / .05).astype("i4"); o = np.lexsort((s_ra, strip)); s_ra, s_de, e1, e2, w, b, strip = (v[o] for v in (s_ra, s_de, e1, e2, w, b, strip)); first = np.searchsorted(strip, np.arange(3602)); P(f"sorted ({time.time() - T0:.0f} s)")
EDM = np.r_[ED, 400, 550, 750, 1000] / 1e3; K = 11; A = {k: np.zeros((4, N, 5, K)) for k in ("sphere", "flat")}; PL = np.zeros((4, N, K)); rad = np.pi / 180
lr = np.linspace(np.log(.055), np.log(1.05), 200); TP = excess(np.exp(lr) * 1e3, 1e11, 0., 1.131e-10 * A0U, 1050.)
for i in range(N):
    chl = D(z[i]); da = chl / (1 + z[i]); th = EDM[-1] / da / rad * 1.0005; j0, j1 = int((de[i] - th + 90) / .05), int((de[i] + th + 90) / .05); dx = th / np.cos(np.radians(abs(de[i]) + th)); q = []
    for j in range(j0, j1 + 1): u, v = first[j], first[j + 1]; q.append(np.arange(u + np.searchsorted(s_ra[u:v], ra[i] - dx), u + np.searchsorted(s_ra[u:v], ra[i] + dx, "right")))
    q = np.concatenate(q)
    if not len(q): continue
    q = q[ZM[b[q]] > z[i] + .2]
    d0, d1, dr = de[i] * rad, s_de[q] * rad, (s_ra[q] - ra[i]) * rad; ww, bb = w[q], b[q]; isc = FAC * da * (1 - chl / D(ZM[bb]))
    # sphere: separation by haversine, bearing of the source seen from the lens and of the lens seen from the source (shapes live at the source)
    h = np.sin((d1 - d0) / 2) ** 2 + np.cos(d0) * np.cos(d1) * np.sin(dr / 2) ** 2; sep = 2 * np.arcsin(np.sqrt(h)); east = np.sin(dr) * np.cos(d0); north = -(np.sin(d0) * np.cos(d1) - np.cos(d0) * np.sin(d1) * np.cos(dr)); m = east ** 2 + north ** 2
    fx, fy = dr * np.cos(d0), d1 - d0; fm = fx * fx + fy * fy
    for k, (sp, x, y, mm) in dict(sphere=(sep, east, north, m), flat=(np.sqrt(fm), fx, fy, fm)).items():
        cc = CR if k == "flat" else 1.; R = sp * da * cc; g = (R >= EDM[0]) & (R < EDM[-1]); t = np.searchsorted(EDM, R[g], "right") - 1; c2, s2 = ((x * x - y * y) / mm)[g], (2 * x * y / mm)[g]; idx = bb[g] * K + t; f1, f2, wg, ic = e1[q][g], e2[q][g], ww[g], isc[g] / cc; W = wg * ic * ic
        if k == "sphere": PL[:, i] = np.bincount(idx, W * np.interp(np.log(R[g]), lr, TP), 4 * K).reshape(4, K) * KG2
        for l, v in enumerate((wg * ic * -(f1 * c2 - f2 * s2), wg * ic * (f1 * s2 + f2 * c2), W, np.ones(len(W)), W * R[g])): A[k][:, i, l] = np.bincount(idx, v, 4 * K).reshape(4, K) * (1 if l == 3 else KG2)
P(f"{N:,} lenses counted again ({time.time() - T0:.0f} s)")
B = np.load(os.path.join(ST, "bins_new.npz"))["O"][:, pick]; nm = ("w et Sc", "w ex Sc", "w", "number", "w R"); bad = 0
for k in ("flat", "sphere"):
    a = A[k]; P(f"--- {k} sky against the stored sums, four source bins, {N:,} lenses, rings 60 to 300 kpc | 300 kpc to 1 Mpc")
    for l, t in enumerate(nm):
        L = []
        for sl in (slice(0, 7), slice(7, 11)):
            x, y = a[:, :, l, sl], B[:, :, l, sl]; L.append((np.sqrt(((x - y) ** 2).sum() / (y ** 2).sum()), np.abs(x - y).max() / np.abs(y).max(), x.sum() / y.sum() if l > 1 else np.nan))
        P(f"{t:8s} root mean square difference over root mean square {L[0][0]:.1e} | {L[1][0]:.1e}; largest over largest {L[0][1]:.1e} | {L[1][1]:.1e}" + (f"; total over stored total {L[0][2]:.6f} | {L[1][2]:.6f}" if l > 1 else ""))
        bad += (L[0][0] > 1e-5) if k == "flat" else 0
    x, y = a[:, :, 3], B[:, :, 3]; P(f"pairs counted {x.sum():,.0f}, stored {y.sum():,.0f}; lens, bin and ring cells with another number {int((x != y).sum()):,} of {x.size:,}")
# what the sphere does to the light: change of the summed shear per ring in units of its own noise (no signal printed)
e = np.sqrt((B[:, :, 1] ** 2).sum((0, 1))); P("sphere less stored, summed over the lenses, in units of the noise of the sum, seven rings: tangential " + " ".join(f"{v:+.3f}" for v in ((A['sphere'] - B)[:, :, 0].sum((0, 1)) / e)[:7]) + "; cross " + " ".join(f"{v:+.3f}" for v in ((A['sphere'] - B)[:, :, 1].sum((0, 1)) / e)[:7]))
bad += np.abs(((A['sphere'] - B)[:, :, :2].sum((0, 1)) / e)[:, :7]).max() > .1
m = PL.sum((0, 1))[:7] / A["sphere"][:, :, 2].sum((0, 1))[:7]; t = ring_excess(1e11, 0., 1.131e-10 * A0U, 1050.); P("light of 10^11 Msun put in source by source, over the ring's area mean used in the model: " + " ".join(f"{v:.4f}" for v in m / t)); bad += np.abs(m / t - 1).max() > .01
P("PASS" if not bad else f"{bad} FAIL"); np.savez(os.path.join(EXT, "cig1_blind", "recount.npz"), pick=pick, sphere=A["sphere"], flat=A["flat"]); P(f"{time.time() - T0:.0f} s")
open(os.path.join(HERE, "b_recount.out"), "w").write("\n".join(OUT) + "\n")
