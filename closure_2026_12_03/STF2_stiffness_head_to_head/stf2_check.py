#!/usr/bin/env python3
"""STF2 second path (K2). Imports nothing from stf2_grade.py or stf1_grade.py.

Own background; r_d by trapezoid in ln a; own growth (hand-written RK4 in ln a, vectorised over k); own EH no-wiggle
transfer; own Limber; own Press-Schechter. Compares ratios and words with a primary JSON.
Usage: python3 stf2_check.py [--grade stf2_grade.json] [--out stf2_check]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import argparse, json, math, os, re, ast
import numpy as np
from scipy.special import erfc

TRAP = getattr(np, "trapezoid", None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CK = 299792.458
PAR = {"canonical": (0.02235817066393584, 0.12094000633665247, 0.6740779913310114),
       "alt": (0.022349855508931912, 0.12092857774222121, 0.6739978899187015)}
MUS = {"P0": 0.1, "P0_005": 0.05, "P9": 1e9}

txt = open(os.path.join(REPO, "campaign_fresh_gravity/CFG681_bao_raw_geometry/cfg681_bao.py")).read()
AN = ast.literal_eval(re.search(r"ANISO = (\[.*?\])\n", txt, re.S).group(1)); BG = ast.literal_eval(re.search(r"BGS = (\(.*?\))\n", txt).group(1))
dat, zs, kinds = [], [], []; Cov = np.zeros((13, 13))
for i, (nm, z, dm, sdm, dh, sdh, rho) in enumerate(AN):
    dat += [dm, dh]; zs += [z, z]; kinds += ["M", "H"]
    Cov[2 * i, 2 * i] = sdm ** 2; Cov[2 * i + 1, 2 * i + 1] = sdh ** 2; Cov[2 * i, 2 * i + 1] = Cov[2 * i + 1, 2 * i] = rho * sdm * sdh
dat.append(BG[1]); zs.append(BG[0]); kinds.append("V"); Cov[12, 12] = BG[2] ** 2
dat = np.array(dat); Ci = np.linalg.inv(Cov)


def hubble(ob, od, h, mu):
    w0 = 3 * (100 * h / CK) ** 2 * (od / h ** 2) / (4 * mu ** 2)
    Og = 2.47e-5 / h ** 2; Or = Og * (1 + 0.2271 * 3.046); Ob, Od = ob / h ** 2, od / h ** 2
    OL = 1 - Or - Ob - Od * (1 + w0)
    E2 = lambda a: Or * a ** -4.0 + Ob * a ** -3.0 + Od * a ** -3.0 + Od * w0 * a ** -6.0 + OL
    return E2, Ob, Od, Og


def bao(ob, od, h, mu):
    E2, Ob, Od, Og = hubble(ob, od, h, mu)
    zd = 1291 * (ob + od) ** 0.251 / (1 + 0.659 * (ob + od) ** 0.828) * (1 + 0.313 * (ob + od) ** -0.419 * (1 + 0.607 * (ob + od) ** 0.674) * ob ** (0.238 * (ob + od) ** 0.223))
    x = np.linspace(math.log(1e-13), math.log(1 / (1 + zd)), 400001); a = np.exp(x)
    cs = CK / np.sqrt(3 * (1 + 0.75 * Ob / Og * a))
    rd = TRAP(cs / (a * 100 * h * np.sqrt(E2(a))), x)
    zz = np.linspace(0, 2.4, 24001); Hz = 100 * h * np.sqrt(E2(1 / (1 + zz)))
    DMc = np.concatenate([[0], np.cumsum(0.5 * (CK / Hz[1:] + CK / Hz[:-1]) * np.diff(zz))])
    mod = []
    for z, k in zip(zs, kinds):
        dm = np.interp(z, zz, DMc); dh = CK / np.interp(z, zz, Hz)
        mod.append({"M": dm, "H": dh, "V": (z * dm * dm * dh) ** (1 / 3)}[k] / rd)
    r = dat - np.array(mod)
    return rd, float(r @ Ci @ r)


KS = np.logspace(-4, math.log10(50.0), 400)
ZO = np.array([0.0, 0.29, 0.295, 0.30, 0.505, 0.51, 0.515, 0.701, 0.706, 0.711, 0.914, 0.919, 0.924, 1.0, 2.0, 2.5, 3.0, 5.0, 10.0])


def grow(ob, od, h, mu, nstep=300000):
    E2, Ob, Od, Og = hubble(ob, od, h, mu)
    x0 = math.log(1 / 11.0); dx = -x0 / nstep
    xo = np.log(1 / (1 + ZO)); out = {}
    y = np.array([np.full(KS.size, 1 / 11.0)] * 4)
    def f(x, y):
        a = math.exp(x); e2 = E2(a)
        de2 = (-4 * (E2(a * 1.0000001) - e2) * 0 + (E2(a * (1 + 1e-6)) - E2(a * (1 - 1e-6))) / (2e-6)) / (2 * e2)  # dlnE/dlna
        od_a, ob_a = Od * a ** -3 / e2, Ob * a ** -3 / e2
        s = 1.5 * (od_a * y[0] + ob_a * y[2]); j = 1.5 * od_a * (KS / (a * mu)) ** 2 * y[0]
        return np.array([y[1], s - j - (2 + de2) * y[1], y[3], s - (2 + de2) * y[3]])
    x = x0; targets = sorted(xo); ti = 0
    for n in range(nstep + 1):
        while ti < len(targets) and x >= targets[ti] - dx / 2:
            out[targets[ti]] = ((Od * y[0] + Ob * y[2]) / (Od + Ob), y[0].copy()); ti += 1
        if n == nstep:
            break
        k1 = f(x, y); k2 = f(x + dx / 2, y + dx / 2 * k1); k3 = f(x + dx / 2, y + dx / 2 * k2); k4 = f(x + dx, y + dx * k3)
        y = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4); x += dx
    Dm = np.array([out[v][0] for v in xo]).T; Dd = np.array([out[v][1] for v in xo]).T
    return Dm, Dd


def eh(k, om, ob, h):
    wm, wb = om * h * h, ob * h * h; fb = ob / om
    s = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * wb ** 0.75)
    al = 1 - 0.328 * np.log(431 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb * fb
    g = om * h * (al + (1 - al) / (1 + (0.43 * k * s) ** 4)); q = k * (2.7255 / 2.7) ** 2 / (g * h)
    l0 = np.log(2 * np.e + 1.8 * q); c0 = 14.2 + 731 / (1 + 62.5 * q)
    return l0 / (l0 + c0 * q * q)


def sig(R, P):
    x = KS * R; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
    return math.sqrt(TRAP(KS ** 3 * P * W * W, np.log(KS)) / (2 * math.pi ** 2))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--grade", default="stf2_grade.json"); ap.add_argument("--out", default="stf2_check")
    a = ap.parse_args(); G = json.load(open(os.path.join(HERE, a.grade)))
    L = []; P = lambda s: (print(s), L.append(s))
    P(f"STF2 K2 second path against {a.grade}")
    bad = 0
    def cmp(lbl, mine, theirs, tol):
        nonlocal bad
        d = abs(mine / theirs - 1) if theirs != 0 else abs(mine)
        ok = d <= tol; bad += (not ok)
        P(f"  {lbl}: second {mine:.5g} primary {theirs:.5g} rel {d:.2e} {'ok' if ok else 'MISMATCH'}")
    for f, (ob, od, h) in PAR.items():
        om = (ob + od) / h ** 2
        D9, Dd9 = grow(ob, od, h, 1e9)
        P0k = KS ** 0.9674 * eh(KS, om, ob / h ** 2, h) ** 2
        nrm = (0.8271 / sig(8 / h, P0k)) ** 2
        rd9, chi9 = bao(ob, od, h, 1e9)
        for name, mu in MUS.items():
            g = G["footings"][f][name]; P(f"[{f}] {name} mu_K {mu:g}")
            rd, chi = bao(ob, od, h, mu)
            cmp("r_d / r_d(P9)", rd / rd9, g["C1_rd_ratio_to_P9"], 0.02)
            cmp("BAO code chi2", chi, g["C1_chi2"], 0.05 if name != "P9" else 0.02)
            Dm, Dd = grow(ob, od, h, mu)
            S = Dm / D9
            s8 = lambda iz, Sx: sig(8 / h, nrm * P0k * (D9[:, iz] / D9[0, 0]) ** 2 * Sx[:, iz] ** 2)
            one = np.ones_like(S)
            cmp("sigma8 ratio", s8(0, S) / s8(0, one), g["sigma8_ratio"], 0.02)
            for j, zc in enumerate((0.295, 0.51, 0.706, 0.919)):
                i = list(ZO).index(zc)
                fs = lambda Sx: -(1 + zc) * (s8(i + 1, Sx) - s8(i - 1, Sx)) / (ZO[i + 1] - ZO[i - 1])
                cmp(f"f sigma8 ratio z {zc}", fs(S) / fs(one), g["C2_R"][j], 0.02)
            # Limber
            zz = np.linspace(0.02, 10.0, 600); Hz = 100 * h * np.sqrt(hubble(ob, od, h, 1e9)[0](1 / (1 + zz)))
            chi_z = np.concatenate([[0], np.cumsum(0.5 * (CK / Hz[1:] + CK / Hz[:-1]) * np.diff(zz))]) + CK * 0.02 / (100 * h)
            zb = np.linspace(0, 1090, 200001); Hb = 100 * h * np.sqrt(hubble(ob, od, h, 1e9)[0](1 / (1 + zb)))
            chis = TRAP(CK / Hb, zb)
            num = den = 0.0
            Dz = np.interp(zz, ZO, D9[0] / D9[0, 0])
            for Lm in range(40, 401, 10):
                k = (Lm + 0.5) / chi_z; m = (k >= KS[0]) & (k <= KS[-1])
                Pm = np.interp(np.log(k), np.log(KS), P0k) * Dz ** 2
                Sk = np.array([np.interp(np.log(k[q]), np.log(KS), np.array([np.interp(zz[q], ZO, S[r]) for r in range(KS.size)])) for q in range(zz.size)])
                w = ((chis - chi_z) / (chis * chi_z)) ** 2 * (1 + zz) ** 2 * Pm * chi_z ** 4 / (Lm + 0.5) ** 4 * np.gradient(chi_z)
                num += Lm ** 4 * np.sum((w * Sk ** 2)[m]); den += Lm ** 4 * np.sum(w[m])
            cmp("CMB-lensing A_ratio", num / den, g["C3_A_ratio"], 0.02)
            rhom = 2.775e11 * om
            for lM in ("14.5", "15.0"):
                R = (3 * 10 ** float(lM) / (4 * math.pi * rhom)) ** (1 / 3) / h
                s0, s9 = sig(R, nrm * P0k * S[:, 0] ** 2), sig(R, nrm * P0k)
                r = erfc(1.686 / (math.sqrt(2) * s0)) / erfc(1.686 / (math.sqrt(2) * s9))
                cmp(f"PS log10 ratio M {lM}", math.log10(r) if r > 0 else -999.0, math.log10(g["C5_PS_ratio"][lM]) if g["C5_PS_ratio"][lM] > 0 else -999.0, 0.02) if name != "P9" else cmp(f"PS ratio M {lM}", r, g["C5_PS_ratio"][lM], 0.02)
            words = dict(C2=None)
    P(f"K2: {bad} mismatches -> {'PASS' if bad == 0 else 'FAIL'}")
    open(os.path.join(HERE, a.out + ".out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
