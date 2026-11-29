"""DWF1 scratch: law residual vs keys at fixed baryonic mass (SPARC). Criteria sha256 d4710728..."""
import sys, os, json, math
import numpy as np
from scipy.stats import spearmanr, rankdata

REPO, OUT = sys.argv[1], sys.argv[2]
ROT = os.path.join(REPO, "research_closure_2026_11_12/euclid_desi_phase2/target_scan/inputs/rotmod")
MRT = os.path.join(REPO, "real_research/data/SPARC_Lelli2016c.mrt")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KPC, G, MSUN = 3.0857e19, 6.674e-11, 1.989e30

gal = {}
for line in open(MRT):
    t = line.split()
    if len(t) < 18 or not t[1].isdigit():
        continue
    try:
        n = t[0]; inc = float(t[5]); L = float(t[7]); Rd = float(t[11]); SBd = float(t[12]); MHI = float(t[13])
        Vf = float(t[15]); Q = int(t[17])
    except ValueError:
        continue
    gal[n] = dict(inc=inc, L=L, Rd=Rd, SBd=SBd, MHI=MHI, Vf=Vf, Q=Q)
assert len(gal) == 175, len(gal)

def resid(name, a0, rmin):
    d = np.loadtxt(os.path.join(ROT, name + "_rotmod.dat"))
    R, Vo, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 3], d[:, 4], d[:, 5]
    vb2 = 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb) + Vg * np.abs(Vg)
    m = (R > rmin) & (vb2 > 0) & (Vo > 0)
    if m.sum() < 2:
        return None
    go = (Vo[m] * 1e3) ** 2 / (R[m] * KPC); gN = vb2[m] * 1e6 / (R[m] * KPC)
    gl = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
    return float(np.median(np.log10(go) - np.log10(gl)))

def partial(y, x, c):
    ry, rx, rc = rankdata(y), rankdata(x), rankdata(c)
    ey = ry - np.polyval(np.polyfit(rc, ry, 1), rc); ex = rx - np.polyval(np.polyfit(rc, rx, 1), rc)
    return spearmanr(ex, ey)

def slope(y, x, c, rng, nb=2000):
    def one(i):
        yy, xx, cc = y[i], x[i], c[i]
        A = np.vstack([np.ones_like(cc), cc, xx]).T
        return np.linalg.lstsq(A, yy, rcond=None)[0][2]
    s0 = one(np.arange(len(y)))
    bs = np.array([one(rng.integers(0, len(y), len(y))) for _ in range(nb)])
    return float(s0), [float(np.percentile(bs, 16)), float(np.percentile(bs, 84))]

rng = np.random.default_rng(1)
res = dict(criteria_sha256="d4710728a4e0381c39b5775fe26288ea37ddbadf905b81f8f500553092cde4c8", footings={})
for f, a0 in A0.items():
    rows = []
    for n, s in gal.items():
        if s["Q"] > 2 or s["inc"] < 30 or s["Vf"] <= 0:
            continue
        Mb = 1e9 * (0.5 * s["L"] + 1.33 * s["MHI"])
        rM = math.sqrt(G * Mb * MSUN / a0) / KPC
        full = resid(n, a0, 0.0); outer = resid(n, a0, 2 * s["Rd"])
        if outer is None:
            continue
        rows.append(dict(name=n, logMb=math.log10(Mb), full=full, outer=outer, K1=math.log10(s["SBd"]),
                         K2=1.33e9 * s["MHI"] / Mb, K3=math.log10(s["Rd"] / rM)))
    c = np.array([r["logMb"] for r in rows])
    out = dict(n=len(rows), K_median_full=float(np.median([r["full"] for r in rows])), keys={})
    for k in ("K1", "K2", "K3"):
        x = np.array([r[k] for r in rows])
        for which in ("outer", "full"):
            y = np.array([r[which] for r in rows])
            rho, p = partial(y, x, c)
            sl, ci = slope(y, x, c, rng)
            sh = np.mean([abs(partial(y, rng.permutation(x), c)[0]) for _ in range(1000)])
            if which == "outer":
                if (abs(rho) < 0.2 or p >= 0.01) and ci[0] <= 0 <= ci[1]: word = "NO FINGERPRINT"
                elif p < 0.01 and not (ci[0] <= 0 <= ci[1]): word = "FINGERPRINT"
                else: word = "WEAK"
            else:
                word = "(reported)"
            out["keys"][f"{k}_{which}"] = dict(partial_rho=float(rho), p=float(p), slope=sl, slope68=ci, shuffled_mean_abs_rho=float(sh), word=word)
    res["footings"][f] = out
json.dump(res, open(OUT, "w"), indent=1)
for f, o in res["footings"].items():
    print(f"[{f}] n {o['n']}  median full residual {o['K_median_full']:+.4f}")
    for k, v in o["keys"].items():
        print(f"  {k:10s} rho {v['partial_rho']:+.3f} p {v['p']:.3g} slope {v['slope']:+.4f} [{v['slope68'][0]:+.4f}, {v['slope68'][1]:+.4f}] noise {v['shuffled_mean_abs_rho']:.3f}  {v['word']}")
