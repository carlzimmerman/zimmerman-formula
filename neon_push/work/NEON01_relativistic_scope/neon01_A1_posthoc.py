#!/usr/bin/env python3
"""NEON01 amendment A1 (POST HOC, AMENDMENTS.md): Part A with the cosmological constant's tension included, and the
zero-gravity radius x_0 of the law's field. Usage: python3 -I -B neon01_A1_posthoc.py OUT.json > OUT.out
Same cells, constants and baryon model as neon01.py. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math
from scipy.optimize import brentq

OUT = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
H0 = 67.4e3 / MPC; OMD = 0.69
rho_L = OMD * 3 * H0**2 / (8 * math.pi * G)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; SUPPLY = {"canonical": 59.49, "alt": 59.50}
B = 0.3
w = lambda s: -s - math.log1p(-s)
X = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
cells = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
P(f"NEON01 A1 POST HOC; rho_Lambda = {rho_L:.4e} kg/m^3 (0.69 rho_crit, H0 67.4), both footings")
rows = []
for cl in cells:
    fo, z, k, lM = cl["footing"], cl["z"], cl["k"], cl["logMb"]
    a0 = FOOT[fo]; M = 10**lM * MSUN; rM = math.sqrt(G * M / a0)
    Rk = cl["x_k"] * rM
    Mb = lambda r: M * r**3 / (r * r + (B * rM)**2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r**2
        return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r: g(r) * r * r / G - Mb(r)
    W = lambda r: a0 * a0 * w(G * Qph(r) / (a0 * r * r)) / (4 * math.pi * G)
    m = lambda r: g(r) * r * r / G
    RL, rL, RW = 0.0, None, 0.0
    n = 2000; r0 = 0.05 * rM
    for i in range(n + 1):
        r = r0 * (Rk / r0) ** (i / n)
        qW = 4 * math.pi * r**3 * W(r) / c**2 / m(r)
        qL = (8 * math.pi / 3) * r**3 * rho_L / m(r)
        if qW + qL > RL: RL, rL, RW = qW + qL, r, qW
    f = lambda x: m(x * rM) - (8 * math.pi / 3) * (x * rM)**3 * rho_L
    x0 = brentq(f, 1.0, 1e5, xtol=1e-10)
    row = dict(footing=fo, z=z, k=k, logMb=lM, x_k=cl["x_k"], x_ta=cl["x_ta"], RL_max=RL, W_part=RW,
               Lambda_part=RL - RW, x0=x0, R0_kpc=x0 * rM / KPC, X_x0=X(x0), supply=SUPPLY[fo],
               x0_over_xta=x0 / cl["x_ta"])
    rows.append(row)
    P(f"{fo:9s} z{z:.1f} k{k} lM {lM:5.2f}: R_L,max {RL:.3e} (Lambda {RL-RW:.3e}, W {RW:.3e}) | x_0 {x0:7.1f} "
      f"({x0*rM/KPC/1e3:5.2f} Mpc), x_ta {cl['x_ta']:6.1f}, x_0/x_ta {x0/cl['x_ta']:.2f} | X(x_0) {X(x0):7.1f} M_b "
      f"vs supply {SUPPLY[fo]}")
grade = {}
for fo in ("canonical", "alt"):
    rs = [r for r in rows if r["footing"] == fo]
    RLmax = max(r["RL_max"] for r in rs)
    word = ("SMOOTH EDGE EXCLUDED IN GR" if RLmax < 1e-3 else "SMOOTH EDGE POSSIBLE" if RLmax >= 1 else "NO VERDICT")
    grade[fo] = dict(RL_max=RLmax, RL_min=min(r["RL_max"] for r in rs), word_by_frozen_lines=word,
                     x0_min=min(r["x0"] for r in rs), x0_max=max(r["x0"] for r in rs),
                     x0_over_xta_min=min(r["x0_over_xta"] for r in rs),
                     X_x0_min=min(r["X_x0"] for r in rs), X_x0_over_supply_min=min(r["X_x0"] for r in rs) / SUPPLY[fo])
    P(f"[{fo}] POST HOC: R_L,max {grade[fo]['RL_min']:.3e}..{RLmax:.3e} -> {word} (frozen lines) | x_0 "
      f"{grade[fo]['x0_min']:.1f}..{grade[fo]['x0_max']:.1f} r_M, x_0/x_ta >= {grade[fo]['x0_over_xta_min']:.2f} | "
      f"X(x_0) >= {grade[fo]['X_x0_min']:.1f} M_b = {grade[fo]['X_x0_over_supply_min']:.2f} x supply")
json.dump(dict(lane="NEON01-A1", post_hoc=True, rho_Lambda=rho_L, rows=rows, grade=grade, log=LOG),
          open(OUT, "w"), indent=1)
