#!/usr/bin/env python3
"""SBC1 stellar-mass rules (FROZEN_CRITERIA.md) and the data-only extraction (no model): X-COP and KiDS-stack measured f*.
    python3 -I sbc1_stars.py      -> sbc1_stars.json, sbc1_stars.out
Imported (read-only) by sbc1_grade.py for the rules. kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
OM, H0 = 0.3, 0.7
def Ez(z): return math.sqrt(OM * (1 + z) ** 3 + 1 - OM)
# ---- A22 (Akino+22 Table 1, Chabrier, BCG + satellites, no ICL), M in M_sun (true M500, h 0.7)
A22 = dict(a_s=0.76, b_s=0.85, a_g=1.95, b_g=1.29, a_bcg=-0.92, b_bcg=0.49)
F_ICL = dict(central=0.07, low=0.0, high=0.40)
IMF = dict(chabrier=1.0, x1p5=1.5, x1p78=10 ** 0.25)
def mstar_a22(M, z, icl=0.07, imf=1.0):
    e = Ez(z); return 1e12 * math.exp(A22["a_s"] + A22["b_s"] * math.log(M * e / 1e14)) / e * (1 + icl) * imf
def mstar_k18(M, imf=1.0): return 10 ** (12.71 + 0.59 * (math.log10(M) - 14.5)) * imf
# ---- K18 Table 1 (9 clusters): M500 [1e14], M*,BCG and M*,non-BCG [1e12] (BCG extrapolated, envelope included)
K18T1 = {"A2142": (15.60, 3.12, 12.22), "A2029": (10.30, 4.14, 8.21), "A85": (7.00, 3.06, 5.28), "A1795": (5.34, 1.47, 4.01),
         "MKW3s": (2.35, 0.79, 1.89), "A2052": (1.86, 1.26, 2.22), "A1991": (1.34, 1.09, 1.77), "MKW4": (0.46, 0.91, 0.97), "RXJ1159": (0.47, 1.38, 0.47)}
UPS_K = dict(central=0.75, low=0.60, high=0.95)
if __name__ == "__main__":
    import numpy as np
    from astropy.io import fits
    LOG = []
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
    OUT = dict(A22=A22, F_ICL=F_ICL, IMF=IMF, UPS_K=UPS_K, K18T1=K18T1)
    # KA5
    m = mstar_a22(1e14, 0.0, icl=0.0); r = math.exp(A22["a_s"] - A22["a_g"])
    ka5 = abs(m - math.exp(0.76) * 1e12) < 1e6 and abs(r - 0.304) < 0.001
    P(f"KA5 A22 at M500 E = 1e14: M* = {m:.4e} (e^0.76 1e12 = {math.exp(0.76) * 1e12:.4e}); M*/M_g = {r:.4f} -> {'PASS' if ka5 else 'FAIL'}")
    OUT["KA5"] = ka5
    # ---- X-COP: M_gas(<R500) from the fgas files (q = 1), M500 Ettori 2019
    XC = os.path.join(REPO, "real_research", "data", "xcop"); J5 = json.load(open(os.path.join(XC, "xcop_r500_ettori2019.json")))
    def lli(x, xp, fp): return float(np.exp(np.interp(math.log(x), np.log(xp), np.log(fp))))
    XT = {}
    for n in sorted(J5):
        if not os.path.isdir(os.path.join(XC, n)): continue
        fg = fits.open(os.path.join(XC, n, f"{n}_fgas_profile.fits"))[1].data
        mg = lli(1.0, np.array(fg["RADIUS"], float), np.array(fg["MGAS"], float)); M = J5[n]["M500"] * 1e14; z = J5[n]["z"]
        msf = os.path.join(XC, n, f"{n}_mstar.fits"); mxc = None
        if os.path.exists(msf):
            ms = fits.open(msf)[2].data; mxc = lli(J5[n]["R500"], np.array(ms["RADIUS"], float) / 1e3, np.array(ms["MSTAR"], float))
        k18d = (K18T1[n][1] + K18T1[n][2]) * 1e12 if n in K18T1 else None
        d = dict(z=z, M500=M, Mgas500=mg, f_gas=mg / M, fs_A22c=mstar_a22(M, z) / mg, fs_K18rel=mstar_k18(M) / mg,
                 fs_K18direct=None if k18d is None else k18d / mg, fs_XC=None if mxc is None else mxc / mg,
                 fs_A22_icl0=mstar_a22(M, z, 0.0) / mg, fs_A22_icl40=mstar_a22(M, z, 0.40) / mg)
        d["fs_primary"] = d["fs_K18direct"] if d["fs_K18direct"] is not None else d["fs_A22c"]
        XT[n] = d
        P(f"X-COP {n:7s} z {z:.4f} M500 {M:.2e} Mgas500 {mg:.2e} (f_gas {mg / M:.3f}) | f* A22c {d['fs_A22c']:.3f} K18rel {d['fs_K18rel']:.3f}"
          + (f" K18direct {d['fs_K18direct']:.3f}" if k18d else "") + (f" XC-file {d['fs_XC']:.3f}" if mxc else "") + f" -> primary {d['fs_primary']:.3f}")
    def med(k): v = [d[k] for d in XT.values() if d[k] is not None]; return float(np.median(v)), len(v)
    XS = {k: med(k) for k in ("fs_primary", "fs_A22c", "fs_K18rel", "fs_K18direct", "fs_XC", "fs_A22_icl0", "fs_A22_icl40")}
    for k, (v, n) in XS.items(): P(f"X-COP median {k}: {v:.4f} (n {n})")
    # K18 direct vs XC files on the 4 matched (same clusters, two stellar censuses)
    for n in K18T1:
        if n in XT and XT[n]["fs_XC"] is not None: P(f"  {n}: K18 direct / X-COP file stars = {XT[n]['fs_K18direct'] / XT[n]['fs_XC']:.2f}")
    OUT["xcop"] = dict(per=XT, med=XS)
    # ---- KiDS stack: X7's 326 clusters (Mgas500 M_sun, M500 1e13 M_sun)
    X7 = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"), allow_pickle=True)
    Mg = np.asarray(X7["Mgas500"], float); M5 = np.asarray(X7["M500"], float) * 1e13; zz = np.asarray(X7["z"], float)
    ok = (Mg > 0) & (M5 > 0)
    def fsv(fn): return np.array([fn(M, z) / g for M, z, g in zip(M5[ok], zz[ok], Mg[ok])])
    ks = dict(A22c=fsv(lambda M, z: mstar_a22(M, z)), K18=fsv(lambda M, z: mstar_k18(M)), A22_icl0=fsv(lambda M, z: mstar_a22(M, z, 0.0)),
              A22_icl40=fsv(lambda M, z: mstar_a22(M, z, 0.40)))
    T3 = np.digitize(Mg[ok], np.quantile(Mg[ok], [1 / 3, 2 / 3]))
    KD = {}
    for k, v in ks.items():
        KD[k] = dict(med=float(np.median(v)), p16=float(np.percentile(v, 16)), p84=float(np.percentile(v, 84)), terc=[float(np.median(v[T3 == t])) for t in range(3)])
        P(f"KiDS X7 ({ok.sum()} clusters) f* {k}: median {KD[k]['med']:.3f} (16-84 {KD[k]['p16']:.3f}-{KD[k]['p84']:.3f}); Mgas terciles {' / '.join(f'{x:.3f}' for x in KD[k]['terc'])}")
    P(f"KiDS X7 median f_gas = Mgas500/M500 {np.median(Mg[ok] / M5[ok]):.3f}; median M500 {np.median(M5[ok]):.2e}")
    OUT["kids"] = KD
    json.dump(OUT, open(os.path.join(HERE, "sbc1_stars.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "sbc1_stars.out"), "w").write("\n".join(LOG) + "\n")
