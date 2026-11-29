#!/usr/bin/env python3
"""NEON04 amendment A1 (POST HOC, written after the frozen scan was read): are the part-B growth rates of the frozen
double-precision scan real, or the splitting of near-double real roots by rounding (about sqrt(1e-16) |omega|)?
For every graded row, the dispersion matrices are rebuilt in mpmath at 50 digits with an exactly Hermitian structure,
and the roots recomputed (i) at the scan's maximum (k R_k, angle), (ii) along k at that angle and (iii) along the angle
at that k. Lines and words are the frozen ones; only the root accuracy changes. Reported beside the frozen reading.
Usage: python3 -I -B neon04_A1_precision.py MAIN.json OUT.json > OUT.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import json, math, os, sys, time
import mpmath as mp

mp.mp.dps = 50
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = json.load(open(sys.argv[1])); OUT = sys.argv[2]
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def build_mp(kp, th, prm, key_on=True):
    b2, gd, sig, c1p, ell, CLp, CTp, L1, L2 = (mp.mpf(prm[k_]) for k_ in ("b2", "gd", "sig", "c1p", "ell", "CL", "CT", "L1", "L2"))
    if not key_on:
        L1 = L2 = mp.mpf(0)
    kp = mp.mpf(kp); th = mp.mpf(th)
    kv = [kp * mp.cos(th), kp * mp.sin(th), mp.mpf(0)]
    D0 = mp.zeros(5, 5); D1 = mp.zeros(5, 5); D2 = mp.zeros(5, 5)
    I = mp.mpc(0, 1)
    def lin(l0=None, l1=None):
        a = [mp.mpc(0)] * 5; b = [mp.mpc(0)] * 5
        for i, v_ in (l0 or {}).items(): a[i] = mp.mpc(v_)
        for i, v_ in (l1 or {}).items(): b[i] = mp.mpc(v_)
        return a, b
    def add(cf, LA, LB):
        (a0, a1), (b0, b1) = LA, LB
        for i in range(5):
            for j in range(5):
                D2[i, j] += cf * (mp.conj(a1[i]) * b1[j] + mp.conj(b1[i]) * a1[j]) / 2
                D1[i, j] += cf * (mp.conj(a0[i]) * b1[j] + mp.conj(a1[i]) * b0[j] + mp.conj(b0[i]) * a1[j] + mp.conj(b1[i]) * a0[j]) / 2
                D0[i, j] += cf * (mp.conj(a0[i]) * b0[j] + mp.conj(b0[i]) * a0[j]) / 2
    LA = lin({0: I * kv[0], 4: 1}, {0: -I}); LE = lin({0: I * kv[0], 1: -1})
    add(1 / (2 * b2), LA, LA)
    for j in range(3):
        Lg = lin({0: I * kv[j]}); add(mp.mpf(-0.5), Lg, Lg)
        Lgw = lin({0: I * kv[j], 1 + j: -1}); add(b2 * L1 / 2, Lgw, Lgw)
    add(-2 * L1, LA, LE); add(b2 * L2, LE, LE)
    Cinv = mp.diag([1 / CLp, 1 / CTp, 1 / CTp]) + (ell ** 2 / 4) * mp.matrix([[kv[i] * kv[j] for j in range(3)] for i in range(3)])
    Cm = Cinv ** -1
    La = [lin({4: I * kv[j]}, {1 + j: -I}) for j in range(3)]
    for i in range(3):
        for j in range(3):
            add(Cm[i, j] / (4 * gd), La[i], La[j])
    Ldiv = lin({1: I * kv[0], 2: I * kv[1], 3: I * kv[2]}); add(-sig ** 2 / (4 * gd), Ldiv, Ldiv)
    for Lc in (lin({2: -kv[2], 3: kv[1]}), lin({1: kv[2], 3: -kv[0]}), lin({1: -kv[1], 2: kv[0]})):
        add(-c1p / (4 * gd), Lc, Lc)
    for j in range(3):
        Lp = lin({4: I * kv[j]}); add(-1 / (2 * gd), Lp, Lp)
    dpp = mp.re(D0[4, 4])
    K = mp.zeros(4, 4); Bm = mp.zeros(4, 4); U = mp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            K[i, j] = D2[i, j] - D1[i, 4] * D1[4, j] / dpp
            Bm[i, j] = D1[i, j] - (D0[i, 4] * D1[4, j] + D1[i, 4] * D0[4, j]) / dpp
            U[i, j] = D0[i, j] - D0[i, 4] * D0[4, j] / dpp
    return K, Bm, U

def max_im(kp, th, prm, key_on=True):
    K, Bm, U = build_mp(kp, th, prm, key_on)
    Ki = K ** -1
    A = mp.zeros(8, 8)
    for i in range(4):
        A[i, 4 + i] = 1
    M1 = -Ki * U; M2 = -Ki * Bm
    for i in range(4):
        for j in range(4):
            A[4 + i, j] = M1[i, j]; A[4 + i, 4 + j] = M2[i, j]
    ev = mp.eig(A, left=False, right=False)
    return float(max(mp.im(e) for e in ev))

# cells and settings, rebuilt exactly as in the main script (cell_numbers, params)
from scipy import integrate
G = 6.6743e-11; CL = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; BPL = 0.3
LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CELLS = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
AEK = json.load(open(os.path.join(REPO, "closure_2026_11_28", "AEK1_aether_kinetic_law_frame", "aek1_numbers.json")))
qd = lambda f, a, b: integrate.quad(f, a, b, limit=800, epsabs=0, epsrel=1e-11)[0]
cellinfo = {}
for cl in CELLS:
    fo, z, k, lM = cl["footing"], cl["z"], cl["k"], cl["logMb"]
    a0 = FOOT[fo]; M = 10 ** lM * MSUN; rM = math.sqrt(G * M / a0)
    Rk = cl["x_k"] * rM; Rta = cl["x_ta"] * rM
    Mb = lambda r: M * r ** 3 / (r * r + (BPL * rM) ** 2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r ** 2; return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    key = f"{fo}|{z:.1f}|{k}|{lM:g}"
    cellinfo[key] = dict(Rk=Rk, v_k=math.sqrt(2 * qd(g, Rk, Rta)), s_gal=AEK["galaxy"][key]["s_gal_kms"] * 1e3, f=fo)
rows_out = {}
for f, Bf in MAIN["B"].items():
    m = Bf["m_used"]; mF = MAIN["A"][f]["m_forest"]
    LL = {"alpha>0": (-m, m * (m + 1)), "alpha<0": (m, m * (m - 1)), "key_off": (0.0, 0.0),
          "alpha>0_forest_m": ((-mF, mF * (mF + 1)) if mF is not None else None)}
    for ck, row in Bf["cells"].items():
        ci = cellinfo[ck]
        for rk, rv in row.items():
            if not isinstance(rv, dict):
                continue
            sl = rk.split("|", 1)[1]
            for c1lab, sc in rv["by_c1"].items():
                if sc["N_tr"] < 0.05 or sc["N_tr"] > 1e3 or sl not in ("alpha>0", "key_off"):
                    continue                                   # graded sign only, near the frozen lines; gradient rows kept as they are
                c1p = sc["sigma"] ** 2 if c1lab == "c1c2=s2" else 2 * CL ** 2 / ci["v_k"] ** 2
                L1, L2 = LL[sl]
                prm = dict(b2=sc["beta"] ** 2, gd=sc["g_d"], sig=sc["sigma"], CL=sc["C_L"], CT=sc["C_T"], c1p=c1p,
                           ell=LSTAR[f] / ci["Rk"], L1=L1, L2=L2)
                kp0, thd0 = sc["at_kRk_theta"]; th0 = math.radians(thd0)
                key_on = sl != "key_off"
                at_max = max_im(kp0, th0, prm, key_on)
                ks = [kp0 * 10 ** (e / 8) for e in range(-8, 9)]
                along_k = [max_im(k_, th0, prm, key_on) for k_ in ks if 1 <= k_ <= 1e5]
                ths = [th0 + math.radians(d) for d in range(-15, 16, 3)]
                along_t = [max_im(kp0, t_, prm, key_on) for t_ in ths if 0 <= t_ <= math.pi]
                best = max([at_max] + along_k + along_t)
                rows_out[f"{f}|{ck}|{rk}|{c1lab}"] = dict(raw_N_tr=sc["N_tr"], at=[kp0, thd0], mp_at_max=at_max, mp_best_local=best)
                P(f"{f} {ck} {rk} {c1lab}: raw N_tr {sc['N_tr']:.4g} at (kR_k {kp0:.3g}, {thd0:.0f} deg); mp50 at that point "
                  f"{at_max:.4g}; best nearby {best:.4g}  ({time.time() - T0:.0f} s)")
json.dump(dict(lane="NEON04", amendment="A1 POST HOC", rows=rows_out, log=LOG), open(OUT, "w"), indent=1)
