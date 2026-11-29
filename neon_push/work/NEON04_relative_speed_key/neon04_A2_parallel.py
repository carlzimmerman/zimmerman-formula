#!/usr/bin/env python3
"""NEON04 amendment A2 (POST HOC, for the comparison with SLP1's 1+1 Hessian): the same part-B scan restricted to k
along the stream (angle 0 and 180 degrees), the only direction a 1+1 reduction sees, at both frozen densities, alpha > 0
at the governing m, key on and key off, c1 c^2 = s^2 (c1 does not enter at these angles). Reported only; no word changes.
The functions build, roots and params are taken verbatim from neon04_numbers.py (source read and executed, not edited).
Usage: python3 -I -B neon04_A2_parallel.py MAIN.json OUT.json > OUT.out"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = json.load(open(sys.argv[1])); OUT = sys.argv[2]
src = open(os.path.join(HERE, "neon04_numbers.py")).read()
seg = src[src.index("def build("):src.index("KGRID = np.logspace")] + src[src.index("def params("):src.index("# ---- KA7")]
G = 6.6743e-11; CL = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
MU_GAL = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}; LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}
KSIGN = 1.0
exec(seg)
from scipy import integrate
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; BPL = 0.3; FLINE = {"canonical": 0.345, "alt": 0.215}
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CELLS = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
AEK = json.load(open(os.path.join(REPO, "closure_2026_11_28", "AEK1_aether_kinetic_law_frame", "aek1_numbers.json")))
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))["footings"]
qd = lambda f, a, b: integrate.quad(f, a, b, limit=800, epsabs=0, epsrel=1e-11)[0]
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
KG = np.logspace(0, 5, 241); TH = np.array([0.0, math.pi])
res = {}
for cl in CELLS:
    fo, z, k, lM = cl["footing"], cl["z"], cl["k"], cl["logMb"]
    a0 = FOOT[fo]; M = 10 ** lM * MSUN; rM = math.sqrt(G * M / a0)
    Rk = cl["x_k"] * rM; Rta = cl["x_ta"] * rM
    Mb = lambda r: M * r ** 3 / (r * r + (BPL * rM) ** 2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r ** 2; return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r: g(r) * r * r / G - Mb(r); hR = 1e-5 * Rk
    key = f"{fo}|{z:.1f}|{k}|{lM:g}"
    x = dict(v_k=math.sqrt(2 * qd(g, Rk, Rta)), Rk=Rk, a0=a0, g_Rk=g(Rk), s_gal=AEK["galaxy"][key]["s_gal_kms"] * 1e3,
             rho_law=(Qph(Rk + hR) - Qph(Rk - hR)) / (2 * hR) / (4 * math.pi * Rk * Rk))
    m = MAIN["B"][fo]["m_used"]
    od = Q15[fo]["main"]["theta"]["omega_d"]
    dens = {"rho_hi": FLINE[fo] * x["rho_law"], "rho_lo": od * 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G) * (1 + z) ** 3}
    row = {}
    for dl, rho in dens.items():
        for lab, on in (("alpha>0", True), ("key_off", False)):
            pr = params(x, fo, rho, -m, m * (m + 1), (x["s_gal"] / x["v_k"]) ** 2)
            best = max(float(roots(*build(kp, TH, pr, key_on=on)[:3], kp).imag.max()) for kp in KG)
            row[f"{dl}|{lab}"] = best
    res[key] = row
    P(f"{key}: k along V only: " + "; ".join(f"{k_} N {v_:.3g}" for k_, v_ in row.items()))
json.dump(dict(lane="NEON04", amendment="A2 POST HOC", rows=res, log=LOG), open(OUT, "w"), indent=1)
