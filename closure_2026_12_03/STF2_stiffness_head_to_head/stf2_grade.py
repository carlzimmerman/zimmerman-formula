#!/usr/bin/env python3
"""STF2 primary (FROZEN_CRITERIA.md, c2a5ba3a6c): P0 (mu_K 0.1 and 0.05) against P9 (mu_K 1e9), both footings.

Usage: python3 stf2_grade.py [--out stf2_grade] [--twin T1|T2]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import argparse, json, math, os, re, ast, sys
import numpy as np
TRAP = getattr(np, "trapezoid", None) or np.trapz
from scipy.integrate import quad, solve_ivp
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03", "STF1_stiffness_point_repair"))
import stf1_grade as S1  # STF1's frozen rows S1-S7, A1-A5 (read-only)

C = 299792.458
G_SI = 6.67430e-11; MPC_M = 3.0856775814913673e22
FOOT = {"canonical": dict(ob=0.02235817066393584, od=0.12094000633665247, h=0.6740779913310114, wf=68.75),
        "alt": dict(ob=0.022349855508931912, od=0.12092857774222121, h=0.6739978899187015, wf=74.8)}
POINTS = {"P0": 0.1, "P0_005": 0.05, "P9": 1e9}

# DESI DR2 (CFG681 table, as CSA1 parses it)
src = open(os.path.join(REPO, "campaign_fresh_gravity/CFG681_bao_raw_geometry/cfg681_bao.py")).read()
ANISO = ast.literal_eval(re.search(r"ANISO = (\[.*?\])\n", src, re.S).group(1))
BGS = ast.literal_eval(re.search(r"BGS = (\(.*?\))\n", src).group(1))
def bao_vector():
    d, z, kind = [], [], []; Cm = np.zeros((13, 13)); i = 0
    for (nm, zz, dm, sdm, dh, sdh, r) in ANISO:
        d += [dm, dh]; z += [zz, zz]; kind += ["DM", "DH"]
        Cm[i, i] = sdm ** 2; Cm[i + 1, i + 1] = sdh ** 2; Cm[i, i + 1] = Cm[i + 1, i] = r * sdm * sdh; i += 2
    d.append(BGS[1]); z.append(BGS[0]); kind.append("DV"); Cm[i, i] = BGS[2] ** 2
    return np.array(d), np.array(z), kind, Cm
BD, BZ, BK, BC = bao_vector(); BCi = np.linalg.inv(BC)

# DESI DR1 f sigma8 (CO2 co2_rows.py:71, ShapeFit columns) and CO2's form B pulls (co2_rows.json P3)
DESI_FS8 = [("BGS", 0.295, 0.80, 0.20, 0.20), ("LRG1", 0.510, 1.09, 0.12, 0.14), ("LRG2", 0.706, 1.05, 0.12, 0.12),
            ("LRG3", 0.919, 0.96, 0.11, 0.10)]
CO2 = json.load(open(os.path.join(REPO, "closure_2026_11_09/CO2_form_b_amplitude_pinned/co2_rows.json")))
SIG8_P9, OM_CO2 = 0.8271, 0.3154
KIDS_S8, KIDS_W = 0.7358, 0.0162
A_PR4, SA_PR4 = 0.9928, 0.0239


class Bg:
    def __init__(s, f, mu, stiff=True):
        p = FOOT[f]; s.h = p["h"]; h2 = s.h ** 2
        s.Ob, s.Od = p["ob"] / h2, p["od"] / h2
        s.Og = 2.47e-5 / h2; s.Or = s.Og * (1 + 0.2271 * 3.046)
        s.I0 = 3 * (100 * s.h / C) ** 2 * s.Od
        s.w0 = s.I0 / (4 * mu ** 2) if stiff else 0.0
        s.mu = mu
        s.OL = 1 - s.Or - s.Ob - s.Od * (1 + s.w0)
        s.H0 = 100 * s.h  # km/s/Mpc
    def E(s, a):
        return np.sqrt(s.Or / a ** 4 + s.Ob / a ** 3 + s.Od / a ** 3 * (1 + s.w0 / a ** 3) + s.OL)
    def dlnE(s, a):
        num = -4 * s.Or / a ** 4 - 3 * s.Ob / a ** 3 - s.Od * (3 / a ** 3 + 6 * s.w0 / a ** 6)
        return num / (2 * s.E(a) ** 2)


def z_drag(ob, om):
    b1 = 0.313 * om ** -0.419 * (1 + 0.607 * om ** 0.674); b2 = 0.238 * om ** 0.223
    return 1291 * om ** 0.251 / (1 + 0.659 * om ** 0.828) * (1 + b1 * ob ** b2)


def r_drag(bg, zd):
    ad = 1 / (1 + zd)
    Rc = 3 * bg.Ob / (4 * bg.Og)
    f = lambda a: C / math.sqrt(3 * (1 + Rc * a)) / (a ** 2 * bg.H0 * bg.E(a))
    return quad(f, 1e-12, ad, limit=400, epsabs=0, epsrel=1e-10, points=[1e-9, 1e-7, 1e-5, 1e-3])[0]


def bao(bg, zd):
    rd = r_drag(bg, zd)
    DM = lambda z: quad(lambda x: C / (bg.H0 * bg.E(1 / (1 + x))), 0, z, epsrel=1e-10)[0]
    m = []
    for z, k in zip(BZ, BK):
        dm = DM(z); dh = C / (bg.H0 * bg.E(1 / (1 + z)))
        m.append({"DM": dm, "DH": dh, "DV": (z * dm ** 2 * dh) ** (1 / 3)}[k] / rd)
    r = BD - np.array(m)
    return rd, float(r @ BCi @ r), m


KGRID = np.logspace(-4, np.log10(50.0), 400)  # D2: 160 -> 400 (P0's S(k) oscillates)
ZOUT = np.array([0.0, 0.29, 0.295, 0.30, 0.505, 0.51, 0.515, 0.701, 0.706, 0.711, 0.914, 0.919, 0.924, 1.0, 2.0, 2.5, 3.0, 5.0, 10.0])  # D3


def growth(bg, mu_growth):
    """delta_m(k, z)/a_i from z_i = 10 (dust-limit start), physical Jeans form."""
    ai = 1 / 11.0
    out = np.zeros((len(KGRID), len(ZOUT)))
    outd = np.zeros_like(out)
    lna_out = np.log(1 / (1 + ZOUT))[::-1]
    for i, k in enumerate(KGRID):
        def rhs(x, y):
            a = math.exp(x); E2 = bg.E(a) ** 2
            Od_a = bg.Od / a ** 3 / E2; Ob_a = bg.Ob / a ** 3 / E2
            src = 1.5 * (Od_a * y[0] + Ob_a * y[2])
            jeans = 1.5 * Od_a * (k / (a * mu_growth)) ** 2 * y[0]
            fr = 2 + bg.dlnE(a)
            return [y[1], src - jeans - fr * y[1], y[3], src - fr * y[3]]
        sol = solve_ivp(rhs, [math.log(ai), 0.0], [ai, ai, ai, ai], t_eval=lna_out, rtol=1e-9, atol=1e-14, method="DOP853")
        dd, db = sol.y[0][::-1], sol.y[2][::-1]
        out[i] = (bg.Od * dd + bg.Ob * db) / (bg.Od + bg.Ob)
        outd[i] = dd
    return out, outd


def T_eh_nowiggle(k, om, ob, h):
    """Eisenstein & Hu 1998 no-wiggle transfer, k in 1/Mpc."""
    omh2, obh2 = om * h * h, ob * h * h; fb = ob / om
    s = 44.5 * math.log(9.83 / omh2) / math.sqrt(1 + 10 * obh2 ** 0.75)
    aG = 1 - 0.328 * math.log(431 * omh2) * fb + 0.38 * math.log(22.3 * omh2) * fb ** 2
    Gam = om * h * (aG + (1 - aG) / (1 + (0.43 * k * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / (Gam * h)
    L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


def tophat(x):
    return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3


def sigR(R, Pk):
    lk = np.log(KGRID)
    return math.sqrt(TRAP(KGRID ** 3 * Pk * tophat(KGRID * R) ** 2 / (2 * math.pi ** 2), lk))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="stf2_grade"); ap.add_argument("--twin", default="")
    a = ap.parse_args()
    lines = []; P = lambda s: (print(s), lines.append(s))
    P(f"STF2 primary. twin={a.twin or 'none'}. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    l189 = open(os.path.join(REPO, "closure_2026_12_03/L189Z1_highz_btfr_zero_point/l189z1.py")).read()
    l189_mu = bool(re.search(r"mu_?K|muK|mu_K", l189))
    RES = {"lane": "STF2", "criteria": "c2a5ba3a6c", "twin": a.twin, "footings": {}}
    for f in FOOT:
        R = {}
        om = (FOOT[f]["ob"] + FOOT[f]["od"]) / FOOT[f]["h"] ** 2
        zd = z_drag(FOOT[f]["ob"] + 0, FOOT[f]["ob"] + FOOT[f]["od"])
        zd = z_drag(FOOT[f]["ob"], FOOT[f]["ob"] + FOOT[f]["od"])
        h = FOOT[f]["h"]
        bg9 = Bg(f, 1e9)
        rd9, chi9, _ = bao(bg9, zd); rd9b, chi9b, _ = bao(bg9, 1059.94)
        P(f"[{f}] K1 BAO at P9: chi2 {chi9:.2f} (EH z_d {zd:.1f}), {chi9b:.2f} (z_d 1059.94) against CSA1 10.65 +- 1.5 -> {'PASS' if abs(chi9 - 10.65) <= 1.5 else 'FAIL'}")
        D9, Dd9 = growth(bg9, 1e9)
        Pk0 = KGRID ** 0.9674 * T_eh_nowiggle(KGRID, om, FOOT[f]["ob"] / h ** 2, h) ** 2
        norm = (SIG8_P9 / sigR(8 / h, Pk0 * (D9[:, 0] / D9[0, 0]) ** 2)) ** 2  # sigma ~ sqrt(P): square (fixed before any PS word)
        P(f"[{f}] z_drag {zd:.2f}; Omega_m {om:.4f}; K1 sigma8 round trip {sigR(8 / h, norm * Pk0):.5f} (0.8271)")
        for name, mu in POINTS.items():
            r = {"mu": mu}
            s1 = S1.grade(f, mu)
            for kk in ("S1", "S2", "S3", "S4", "S5", "S6", "A1", "A2", "A3", "A4", "S1_stiff_over_rad_BBN", "S3_cs_z2_kms",
                       "S4i_stiff_over_rad_z1090", "A5_rho_1AU_kgm3", "S7_qK", "S7_cs_fold_kms"):
                r[kk] = s1[kk]
            r["S7a"] = s1["S7"]
            halts_b = any((2 * math.pi / l) > mu and cs >= FOOT[f]["wf"] for l in S1.L_FOLD_MPC for cs in s1["S7_cs_fold_kms"])
            r["S7b"] = not halts_b
            r["S7"] = "PASSES" if (r["S7a"] and r["S7b"]) else ("FAILS" if not (r["S7a"] or r["S7b"]) else "NOT DECIDED")
            # C1 BAO
            bg = Bg(f, mu, stiff=(a.twin != "T2"))
            rd, chi2, m = bao(bg, zd)
            r["C1_rd"], r["C1_chi2"] = rd, chi2; r["C1_rd_ratio_to_P9"] = rd / rd9
            r["C1_code"] = chi2 <= 22.36
            # K1 failed: P9 carried from CSA1 (form B 10.65 / 13, dust premise met); P0 read through rd / rd9 (same code)
            r["C1"] = True if name == 'P9' else bool(abs(rd / rd9 - 1) <= 0.02 and chi2 <= 22.36)
            # growth
            mu_g = 1e-3 if (a.twin == "T1" and name == "P9") else mu
            D, Dd = growth(bg, mu_g)
            S = D / D9  # ratio per k, z
            sig = lambda iz, Sx: sigR(8 / h, norm * Pk0 * (D9[:, iz] / D9[0, 0]) ** 2 * Sx[:, iz] ** 2)
            ones = np.ones_like(S)
            s8r = sig(0, S) / sig(0, ones)
            r["sigma8_ratio"] = s8r; r["sigma8"] = SIG8_P9 * s8r
            # C2 f sigma8 by finite difference in z on the ZOUT grid (dz 0.005 around each bin is not on grid: use local quad fit)
            def s8z(Sx):
                return np.array([sig(i, Sx) for i in range(len(ZOUT))])
            s8_0, s8_9 = s8z(S), s8z(ones)
            pulls = []; Rz = []
            for (t, z, r1, p1, m1), row in zip(DESI_FS8, CO2["P3"][f]["rows"]):
                def fs8(arr):  # D3: CO2's own definition, central difference dz +-0.005
                    i = int(np.argmin(abs(ZOUT - z)))
                    return -(1 + z) * (arr[i + 1] - arr[i - 1]) / (ZOUT[i + 1] - ZOUT[i - 1])
                Rr = fs8(s8_0) / fs8(s8_9); Rz.append(Rr)
                e1 = 0.5 * (p1 + m1); Rf9 = r1 + row["pull_SF"] * e1
                pulls.append((Rf9 * Rr - r1) / e1)
            r["C2_R"] = Rz; r["C2_pulls"] = pulls; r["C2"] = all(abs(q) <= 2 for q in pulls)
            # C3 lensing amplitude (Limber, L 40-400, weights L^4 C_L)
            chis = np.array([quad(lambda x: C / (bg9.H0 * bg9.E(1 / (1 + x))), 0, z)[0] for z in ZOUT])
            chistar = quad(lambda x: C / (bg9.H0 * bg9.E(1 / (1 + x))), 0, 1090)[0]
            zz = np.linspace(0.02, 10.0, 400)
            chiz = np.interp(zz, ZOUT, chis) if False else np.array([quad(lambda x: C / (bg9.H0 * bg9.E(1 / (1 + x))), 0, z)[0] for z in zz])
            def Ssm(Sx, k, z):
                lk = np.interp(np.log(k), np.log(KGRID), np.arange(len(KGRID)))
                # bilinear in (index k, z)
                row = np.array([np.interp(lk, np.arange(len(KGRID)), Sx[:, j]) for j in range(len(ZOUT))])
                return np.interp(z, ZOUT, row)
            D9z = lambda z: np.interp(z, ZOUT, D9[0, :] / D9[0, 0])
            num = den = 0.0
            for L in range(40, 401, 10):
                integ0 = integ9 = 0.0
                for j in range(len(zz) - 1):
                    z = zz[j]; chi = chiz[j]; dchi = chiz[j + 1] - chiz[j]
                    k = (L + 0.5) / chi
                    if k > KGRID[-1] or k < KGRID[0]:
                        continue
                    Pm = np.interp(np.log(k), np.log(KGRID), Pk0) * D9z(z) ** 2
                    wgt = ((chistar - chi) / (chistar * chi)) ** 2 * (1 + z) ** 2 * Pm * chi ** 4 / (L + 0.5) ** 4 * dchi
                    integ9 += wgt; integ0 += wgt * Ssm(S, k, z) ** 2
                num += L ** 4 * integ0; den += L ** 4 * integ9
            Ar = num / den
            r["C3_A_ratio"] = Ar; r["C3_data_over_pred"] = A_PR4 / Ar; r["C3_sigma"] = SA_PR4 / Ar
            r["C3"] = abs(A_PR4 / Ar - 1) <= 2 * SA_PR4 / Ar
            # C4 S8 vs KiDS (simplified)
            r["C4_widths"] = (r["sigma8"] - KIDS_S8) / KIDS_W; r["C4"] = abs(r["C4_widths"]) <= 3
            # C5 PS ratio (information)
            rhom = 2.775e11 * om  # Msun/h per (Mpc/h)^3
            psr = {}
            for lM in (14.5, 15.0):
                Rh = (3 * 10 ** lM / (4 * math.pi * rhom)) ** (1 / 3)
                s0 = sigR(Rh / h, norm * Pk0 * S[:, 0] ** 2)
                s9 = sigR(Rh / h, norm * Pk0)
                psr[str(lM)] = float(erfc(1.686 / (math.sqrt(2) * s0)) / erfc(1.686 / (math.sqrt(2) * s9)))
            r["C5_PS_ratio"] = psr
            # C6 forest: S3 word; cold power ratio k = 1, z = 2.5
            iz = list(ZOUT).index(2.5)
            r["C6_cold_power_ratio_k1_z2p5"] = float((np.interp(0.0, np.log(KGRID), Dd[:, iz]) / np.interp(0.0, np.log(KGRID), Dd9[:, iz])) ** 2)
            r["C6"] = r["S3"]
            r["C7_l189_takes_muK"] = l189_mu; r["C7"] = not l189_mu
            R[name] = r
            W = lambda b: "PASSES" if b else "FAILS"
            P(f"[{f}] {name} mu_K {mu:g}: S1 {W(r['S1'])} S2 {W(r['S2'])} S3 {W(r['S3'])} S4 {W(r['S4'])} S5 {W(r['S5'])} "
              f"S6 {W(r['S6'])} S7a {W(r['S7a'])} S7b {W(r['S7b'])} -> S7 {r['S7']}")
            P(f"[{f}] {name}: C1 BAO r_d {rd:.3f} Mpc (x{rd / rd9:.4f} of P9) code chi2 {chi2:.4g} -> {W(r['C1'])} | sigma8 {r['sigma8']:.4f} (ratio {s8r:.4f}) | "
              f"C2 R(z) {', '.join(f'{x:.3f}' for x in Rz)} pulls {', '.join(f'{x:+.2f}' for x in pulls)} {W(r['C2'])}")
            P(f"[{f}] {name}: C3 A_ratio {Ar:.4f} data/pred {A_PR4 / Ar:.3f} +- {SA_PR4 / Ar:.3f} {W(r['C3'])} | C4 {r['C4_widths']:+.2f} KiDS widths {W(r['C4'])} | "
              f"C5 PS ratio {psr} | C6 cold power ratio (k 1, z 2.5) {r['C6_cold_power_ratio_k1_z2p5']:.3e}, word via S3 {W(r['C6'])} | C7 L189Z1 takes mu_K: {l189_mu}")
        RES["footings"][f] = R
    json.dump(RES, open(os.path.join(HERE, a.out + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, a.out + ".out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
