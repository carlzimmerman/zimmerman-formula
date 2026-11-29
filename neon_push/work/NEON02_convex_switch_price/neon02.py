#!/usr/bin/env python3
"""NEON02: is the switch price (CKC1 lemma U1) a wall for every convex dust term? Frozen criteria: CRITERIA.md.
Usage: python3 -I -B neon02.py OUT.json [--mutate MT1|MT2] > OUT.out
Reads (read-only): CKC1 ckc1.json (cells, KA2, KA3, delta_T2). SI throughout. Written by Claude (Opus 5.5) on an idea
of Gemini's "Neon". Cold dark energy is a gravitating field component, never a particle. kappa = 1/2, 5.41 FITTED."""
import os, sys, json, math
import numpy as np
import sympy as sp
from scipy.integrate import quad

MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
OUT = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
KAPPA4PI = 4 * math.pi * G / c**2                                  # K in m/kg (c = 1 conventions, SI)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU_KIDS = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}            # KiDS ceilings (SLR1 W1; CKC1)
MU_COLD = 198 / MPC                                                # the CMB line, used only for MT1's excess
F_H8 = {"canonical": 0.33, "alt": 0.19}
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
P(f"NEON02; criteria {sha[:12]}; mutate {MUT}")
X = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
dX = lambda x: 2 * x / math.sqrt(1 + 4 * x * x)

# ---------------- Part 1: sympy (KA1) and the random convex test
h, N, ka, kb, hs, m = sp.symbols("h N k_a k_b h_s m", positive=True)
Hq = lambda k: sp.simplify(N * (N / k) - k * (N / k) ** 2 / 2)       # sup_h [N h - k h^2/2], attained at h = N/k
ka1 = sp.simplify(Hq(ka) - Hq(kb) - (N**2 / 2) * (1 / ka - 1 / kb)) == 0
hstar = sp.solve(sp.diff(N * h - kb * h**2 / 2, h), h)[0]          # the maximiser of N h - kb h^2/2
ka1 = ka1 and sp.simplify(hstar - N / kb) == 0
# zero-point identity: sup_{h >= h_s} [N h - m (h - h_s)^2 / 2] = N h_s + N^2/(2m), attained at h = h_s + N/m
zp_val = sp.simplify((N * (hs + N / m) - m * (N / m) ** 2 / 2) - (N * hs + N**2 / (2 * m)))
zp_stat = sp.simplify(sp.diff(N * h - m * (h - hs) ** 2 / 2, h).subs(h, hs + N / m))
ZP_IDENT = (zp_val == 0) and (zp_stat == 0)
P(f"KA1 (sympy): quadratic bound is an equality equal to U1: {ka1}; zero-point price identity N h_s: {ZP_IDENT}")

rng = np.random.default_rng(20261129)
hg = np.linspace(0.0, 60.0, 6001); dh = hg[1] - hg[0]
def from_curv(k2):
    k1 = np.concatenate([[0.0], np.cumsum(0.5 * (k2[1:] + k2[:-1]) * dh)])
    k0 = np.concatenate([[0.0], np.cumsum(0.5 * (k1[1:] + k1[:-1]) * dh)])
    return k0
def legendre(K, Nv):
    return np.max(Nv * hg - K)
viol1a = viol1b = 0; worst1a = 0.0; ntest = 10000
for t in range(ntest):
    nb = rng.integers(1, 5)
    k2b = 0.5 + np.sum([rng.uniform(0, 5) * np.exp(-((hg - rng.uniform(0, 30)) / rng.uniform(0.5, 10)) ** 2) for _ in range(nb)], axis=0)
    if MUT == "MT2":
        k2a = k2b * rng.uniform(0.05, 1.0) + rng.uniform(0, 8) * np.exp(-((hg - rng.uniform(0, 5)) / 1.0) ** 2)
    else:
        k2a = k2b * np.clip(rng.uniform(0.05, 1.0) + 0.3 * np.sin(hg / rng.uniform(1, 10)), 0.01, 1.0)
    Kb, Ka = from_curv(k2b), from_curv(k2a)
    for Nv in (0.5, 2.0, 6.0):
        Hb, Ha = legendre(Kb, Nv), legendre(Ka, Nv)
        if Ha < Hb - 1e-9 * max(1.0, abs(Hb)):
            viol1a += 1; worst1a = max(worst1a, (Hb - Ha) / max(1e-30, abs(Hb)))
        kbmin = float(np.min(k2b))
        # (1b) premise: K_before >= kb h^2/2 everywhere (kb = min K''_before); K_after <= ka h^2/2 on [0, N/ka]
        kav = float(np.max(k2a)); bound = 0.5 * Nv**2 * (1 / kav - 1 / kbmin)
        if (Nv / kav) <= hg[-1] and Ha - Hb < bound - 1e-6 * max(1.0, abs(bound)):
            viol1b += 1
part1 = "HOLDS" if (viol1a == 0 and viol1b == 0 and ka1) else "FAILS"
P(f"Part 1 random test: {ntest} convex pairs x 3 charges; (1a) violations {viol1a} (worst rel {worst1a:.2e}); "
  f"(1b) violations {viol1b} -> {part1}")

# ---------------- Part 2 / 3 on CKC1's cells
ck = json.load(open(os.path.join(REPO, "closure_2026_11_28", "CKC1_count_key_carrier", "ckc1.json")))["U1"]
rows = []
for key, cell in ck.items():
    fo, lM, k = key.split("|"); lM = float(lM); k = int(k)
    a0 = FOOT[fo]; M = 10**lM * MSUN; rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25
    Rk = cell["R_k_kpc"] * KPC; xk = Rk / rM
    # KA2: c_in with the point-mass law density at R_k and the KiDS ceiling
    rho_law = M * dX(xk) / (4 * math.pi * Rk**2 * rM)
    c_in = 2 * math.pi * G * rho_law / MU_KIDS[fo] ** 2
    ka2 = abs(c_in / vf**2 / cell["c_in_vf2"] - 1)
    ka3 = abs(X(xk) / cell["C_law"] - 1)
    res = {}
    for b in (0.3, 0.1, 1.0):
        def g(r, b=b):
            gN = G * M * r / (r * r + (b * rM) ** 2) ** 1.5
            return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
        D0 = quad(g, 0.0, Rk, limit=800, epsabs=0, epsrel=1e-11)[0]        # Phi(R_k) - Phi(0), J/kg
        res[b] = D0
    D0 = res[0.3]
    hs_c2 = D0 * (0.5 if MUT == "MT1" else 1.0)
    # check (iii): static excess at the centre for h_ref = 0, with the (unchanged, cold) stiffness at the CMB line
    excess = MU_COLD**2 * max(0.0, D0 - hs_c2) / c**2 / KAPPA4PI                 # kg/m^3
    Pzp = hs_c2 / vf**2
    row = dict(footing=fo, logMb=lM, k=k, R_k_kpc=cell["R_k_kpc"], x_k=xk, v_f_kms=vf / 1e3,
               KEmax_vf2=cell["KEmax_vf2"], c_in_vf2_ckc1=cell["c_in_vf2"], c_in_vf2_here=c_in / vf**2,
               P_zp_vf2=Pzp, P_zp_vf2_b01=res[0.1] / vf**2, P_zp_vf2_b10=res[1.0] / vf**2,
               P_zp_over_KEmax=Pzp / cell["KEmax_vf2"], undercut=cell["c_in_vf2"] / Pzp,
               payable=Pzp <= cell["KEmax_vf2"], static_excess_kgm3=excess,
               delta_T2=cell["delta_T2"], C_law=cell["C_law"], delta_H8=F_H8[fo] / cell["C_law"],
               KA2=ka2, KA3=ka3)
    rows.append(row)
    P(f"{fo:9s} lM {lM:5.2f} k{k}: x_k {xk:6.2f}  P_zp {Pzp:5.2f} v_f^2 (b0.1 {res[0.1]/vf**2:5.2f}, b1.0 "
      f"{res[1.0]/vf**2:5.2f})  KE_max {cell['KEmax_vf2']:5.2f}  ratio {Pzp/cell['KEmax_vf2']:5.2f}  "
      f"c_in/P_zp {cell['c_in_vf2']/Pzp:6.1f}  excess {excess:.2e}  dT2 {cell['delta_T2']:.4f}  dH8 "
      f"{F_H8[fo]/cell['C_law']:.4f}  KA2 {ka2:.1e} KA3 {ka3:.1e}")

grade = {}
for fo in ("canonical", "alt"):
    rs = [r for r in rows if r["footing"] == fo]
    npay = sum(r["payable"] for r in rs)
    iii_ok = all(r["static_excess_kgm3"] == 0.0 for r in rs)
    w2 = "ZERO-POINT SWITCH PAYABLE" if npay >= 1 else "ZERO-POINT SWITCH SHORT"
    if not iii_ok:
        w2 = "CHECK (iii) FAILS (static excess nonzero)"
    dH8 = max(r["delta_H8"] for r in rs)
    w3 = "TOLERANCE SURVIVES THE CLASS" if dH8 <= 0.10 else "TOLERANCE RELAXES"
    ka2m = max(r["KA2"] for r in rs); ka3m = max(r["KA3"] for r in rs)
    kas = ka1 and ZP_IDENT and ka2m <= 1e-3 and ka3m <= 1e-3
    if part1 != "HOLDS" or not kas:
        lane = "NO VERDICT"
    elif w2 == "ZERO-POINT SWITCH PAYABLE":
        lane = "SOFTENING PRICE IS A THEOREM; NOT A CLASS WALL"
    elif w2 == "ZERO-POINT SWITCH SHORT":
        lane = "SOFTENING PRICE IS A THEOREM; THE WALL WEAKENS AND STANDS"
    else:
        lane = "NO VERDICT"
    grade[fo] = dict(part1=part1, part2=w2, payable_cells=npay, P_zp_over_KEmax=(min(r["P_zp_over_KEmax"] for r in rs),
                     max(r["P_zp_over_KEmax"] for r in rs)), undercut=(min(r["undercut"] for r in rs),
                     max(r["undercut"] for r in rs)), part3=w3, delta_H8=(min(r["delta_H8"] for r in rs), dH8),
                     delta_T2=(min(r["delta_T2"] for r in rs), max(r["delta_T2"] for r in rs)),
                     KA2=ka2m, KA3=ka3m, lane=lane)
    g_ = grade[fo]
    P(f"[{fo}] Part1 {part1} | Part2 {w2} ({npay}/8 payable; P_zp/KE_max {g_['P_zp_over_KEmax'][0]:.2f}-"
      f"{g_['P_zp_over_KEmax'][1]:.2f}; undercuts c_in by {g_['undercut'][0]:.1f}-{g_['undercut'][1]:.1f}x) | Part3 {w3} "
      f"(delta_H8 {g_['delta_H8'][0]:.4f}-{dH8:.4f} vs delta_T2 {g_['delta_T2'][0]:.4f}-{g_['delta_T2'][1]:.4f}) | "
      f"KA2 {ka2m:.1e} KA3 {ka3m:.1e} | LANE: {lane}")
json.dump(dict(lane="NEON02", mutate=MUT, criteria_sha256=sha, part1=dict(tests=ntest, viol_1a=viol1a,
               viol_1b=viol1b, word=part1, KA1=bool(ka1), zero_point_identity=bool(ZP_IDENT)), rows=rows, grade=grade,
               log=LOG), open(OUT, "w"), indent=1)
